## Usage: 
## python3 scHBB_denoise.py ALLELES_TXT GENOTYPE_TXT [KNOWN_HOMO_FILE|None] [OUTPUT_TSV]

import ast
import os
import sys
from collections import Counter
import pandas as pd
import matplotlib.pyplot as plt


def _binom_sf(k, n, p):
    """
    P(X >= k) for X ~ Binomial(n, p), computed without scipy (whose install
    in this environment has a numpy ABI mismatch). Exact, via the standard
    pmf(i) -> pmf(i+1) recurrence, which avoids computing raw factorials.
    """
    if k <= 0:
        return 1.0
    if k > n:
        return 0.0
    if p <= 0:
        return 0.0
    if p >= 1:
        return 1.0

    q = 1 - p
    pmf = q ** n          # P(X = 0)
    cdf = pmf              # sum_{i=0}^{k-1} P(X = i)
    for i in range(1, k):
        pmf *= (n - i + 1) / i * (p / q)
        cdf += pmf

    return max(0.0, min(1.0, 1 - cdf))


# ---------------------------------------------------------------------------
# Pool-wide background distribution
# ---------------------------------------------------------------------------

def pool_allele_distribution(cells):
    """
    Aggregate allele read counts across every cell in the pool, regardless
    of which cell barcode a read came from.

    Returns
    -------
    background_freq : dict {label: frequency}, sums to 1 (empty if no reads).
    pool_counts      : Counter {label: total pool-wide read count}.
    """
    pool_counts = Counter()
    for bc in cells:
        for allele in cells[bc]["allele"]:
            count, label = allele[0], allele[1]
            if count in ("*", 0):
                continue
            pool_counts[label] += count

    total = sum(pool_counts.values())
    background_freq = {label: n / total for label, n in pool_counts.items()} if total else {}

    return background_freq, pool_counts


def background_distribution_to_dataframe(background_freq, pool_counts):
    """Tabulate the pool-wide background distribution for QC/reporting."""
    rows = [(label, pool_counts[label], background_freq[label]) for label in pool_counts]
    df = pd.DataFrame(rows, columns=["Genotype", "Pool_count", "Background_freq"])
    return df.sort_values("Pool_count", ascending=False).reset_index(drop=True)


def plot_background_distribution(background_df, figname, top_n=50):
    """Bar plot of Genotype vs Background_freq for the top_n most abundant
    genotypes in the pool (background_df from background_distribution_to_dataframe)."""
    top = background_df.head(top_n)

    fig, ax = plt.subplots()
    fig.set_size_inches(10.5, 10.5)

    ax.bar(top["Genotype"], top["Background_freq"])
    plt.xlabel('Genotype', fontweight ='bold', fontsize = 12)
    plt.ylabel('Background frequency', fontweight ='bold', fontsize = 12)
    plt.title('Pool-wide background distribution (top {})'.format(top_n), fontweight ='bold', fontsize = 12)
    plt.xticks(rotation=90, fontsize = 8)

    plt.savefig(figname, dpi=300, bbox_inches='tight')
    plt.close(fig)


# ---------------------------------------------------------------------------
# Contamination rate estimation
# ---------------------------------------------------------------------------

def _second_label(allele_list):
    """Label of the 2nd-ranked allele (by count) in a cell's allele list, or None."""
    ranked = sorted((a for a in allele_list or [] if a[0] not in ("*", 0)),
                    key=lambda a: a[0], reverse=True)
    return ranked[1][1] if len(ranked) > 1 else None


def estimate_rho_from_genotype(genotype_file, cells, background_freq, min_reads=20, trim=0.25):
    """
    Estimate the pool-wide contamination fraction (rho) from the valid/total
    read ratio in a _genotype.txt / _BE_genotype.txt file: the share of a
    cell's reads that originate from other cells rather than its own
    transcript(s).

    Total_valid_count is the reads of a cell's top 2 alleles (the ones used
    to call its genotype), so Total_count - Total_valid_count are reads that
    can only be contamination. Contamination follows the pool background,
    so a fraction bg_1 + bg_2 of it also lands on the cell's own 2 alleles
    and is hidden in Total_valid_count; correcting for that:

        rho = sum(Total_count - Total_valid_count)
              / sum(Total_count * (1 - bg_1 - bg_2))

    summed (depth-weighted) over cells with Total_count >= min_reads,
    homozygous and heterozygous alike. For a homozygous cell the 2nd allele
    is itself contamination; leaving its reads out of the numerator and its
    bg out of the denominator keeps the estimate unbiased.

    To limit outliers (e.g. doublets/multi cells, miscalled genotypes), the
    cells are ranked by their own per-cell rho (the same ratio for one
    cell), and only the middle cells are summed: `trim` of the cells are
    dropped from each end (default 0.25 -> middle 50%; 0 -> all cells).
    Ranking uses the bg-corrected per-cell rho rather than the raw
    valid/total ratio, so cells aren't trimmed just for carrying a genotype
    that is common/rare in the pool.

    For HDR homozygous calls, print_output() repeats Allele_1 as Allele_2,
    so the real 2nd-ranked label is taken from that cell's alleles in
    `cells` (from _alleles.txt).

    Returns
    -------
    dict with
      "rho"           : contamination fraction from the middle cells
                        (0.0 if no cell qualifies),
      "off_fraction"  : uncorrected 1 - sum(Total_valid_count) / sum(Total_count)
                        over the same middle cells,
      "n_cells"       : number of middle cells used,
      "rho_all_cells" : rho without trimming, for comparison,
      "n_all_cells"   : number of cells with Total_count >= min_reads.
    """
    per_cell = []  # (per-cell rho, off-top-2 reads, bg-corrected reads, total reads)

    with open(genotype_file) as f:
        header = f.readline().rstrip("\n").split("\t")
        idx = {col: header.index(col) for col in
               ("Cell_BC", "Allele_1", "Allele_2", "Total_valid_count", "Total_count")}
        for line in f:
            fields = line.rstrip("\n").split("\t")
            if len(fields) < len(header):
                continue
            try:
                valid = int(fields[idx["Total_valid_count"]])
                total = int(fields[idx["Total_count"]])
            except ValueError:
                continue
            if total < min_reads:
                continue

            allele_1, allele_2 = fields[idx["Allele_1"]], fields[idx["Allele_2"]]
            if allele_2 == allele_1:
                allele_2 = _second_label(cells.get(fields[idx["Cell_BC"]], {}).get("allele"))

            own_freq = background_freq.get(allele_1, 0.0)
            if allele_2 is not None:
                own_freq += background_freq.get(allele_2, 0.0)
            if own_freq >= 1:
                continue

            off_reads = total - valid
            expected_reads = total * (1 - own_freq)
            per_cell.append((off_reads / expected_reads, off_reads, expected_reads, total))

    def pooled_rho(rows):
        denominator = sum(r[2] for r in rows)
        return min(sum(r[1] for r in rows) / denominator, 1.0) if denominator > 0 else 0.0

    per_cell.sort(key=lambda r: r[0])
    n_trim = int(len(per_cell) * trim)
    middle = per_cell[n_trim:len(per_cell) - n_trim]

    total_reads = sum(r[3] for r in middle)
    return {
        "rho": pooled_rho(middle),
        "off_fraction": sum(r[1] for r in middle) / total_reads if total_reads > 0 else 0.0,
        "n_cells": len(middle),
        "rho_all_cells": pooled_rho(per_cell),
        "n_all_cells": len(per_cell),
    }


def estimate_rho_from_known_homozygous(cells, background_freq, known_homozygous_barcodes, min_reads=20):
    """
    Estimate rho from cells with independently known homozygous genotype
    (e.g. from a benchmark panel; see load_known_homozygous()).

    For each such cell, any read carrying a label other than its top
    (true) allele can only be contamination, so the ratio of observed
    off-allele reads to the off-allele reads expected under the pool
    background gives a per-cell rho estimate. The returned rho is the
    depth-weighted average across all calibration cells with >= min_reads.

    Returns (rho, n_cells); rho is 0.0 if no calibration cell qualifies.
    """
    numerator = 0.0
    denominator = 0.0
    n_cells = 0

    for bc in known_homozygous_barcodes:
        if bc not in cells:
            continue
        alleles = sorted(
            (a for a in cells[bc]["allele"] if a[0] not in ("*", 0)),
            key=lambda a: a[0], reverse=True,
        )
        if not alleles:
            continue

        total = sum(a[0] for a in alleles)
        if total < min_reads:
            continue

        top_count, top_label = alleles[0][0], alleles[0][1]
        off_dominant_freq = 1 - background_freq.get(top_label, 0)
        if off_dominant_freq <= 0:
            continue

        numerator += (total - top_count)
        denominator += total * off_dominant_freq
        n_cells += 1

    rho = numerator / denominator if denominator > 0 else 0.0
    return min(rho, 1.0), n_cells


# ---------------------------------------------------------------------------
# Per-cell noise reduction
# ---------------------------------------------------------------------------

def denoise_cell(allele_list, background_freq, rho, alpha=0.05):
    """
    Reduce cross-cell contamination noise in one cell's allele counts.

    For every allele label observed in the cell, the number of reads
    expected purely from contamination is:

        expected = rho * total_reads * background_freq[label]

    Each allele's observed count is corrected by subtracting this
    expectation (floored at 0), and is additionally tested against a
    one-sided binomial null of "this many or more reads are consistent
    with contamination alone" (H0: reads ~ Binomial(total_reads,
    rho * background_freq[label]), alternative "greater"). Labels that
    fail to reject H0 (p >= alpha) are dropped as noise; the top allele is
    always kept regardless of its p-value.

    Parameters
    ----------
    allele_list : list of [count, label, ...] entries for one cell, as
                  stored in cells[bc]["allele"]. Trailing fields (UMIs,
                  target regions, etc.) are preserved.
    background_freq : dict from pool_allele_distribution().
    rho : contamination fraction from estimate_rho_from_genotype() or
                  estimate_rho_from_known_homozygous().
    alpha : significance threshold for calling an allele real signal.

    Returns
    -------
    denoised : list of [corrected_count, label, *rest] entries, sorted by
               corrected_count descending.
    pvals : dict {label: p_value}, for QC/logging.
    """
    valid = [a for a in allele_list if a[0] not in ("*", 0)]
    if not valid:
        return list(allele_list), {}

    total = sum(a[0] for a in valid)

    scored = []
    pvals = {}
    for entry in valid:
        count, label = entry[0], entry[1]
        p_noise = min(max(rho * background_freq.get(label, 0.0), 0.0), 1.0)
        expected_noise = p_noise * total
        corrected_count = max(0, round(count - expected_noise))

        pval = _binom_sf(count, total, p_noise)
        pvals[label] = pval

        scored.append(([corrected_count, label] + list(entry[2:]), pval))

    scored.sort(key=lambda x: x[0][0], reverse=True)

    denoised = [scored[0][0]]
    denoised += [entry for entry, pval in scored[1:] if pval < alpha]

    # rank_by_group() (HDR/categorization mode) assumes >= 2 allele entries
    # always exist (the live pipeline pre-seeds one per known type); denoising
    # can legitimately collapse a confidently-homozygous cell down to 1
    # entry, so pad it back out, matching rank_by_group_BE's own convention.
    if len(denoised) < 2:
        if len(denoised[0]) >= 4:
            denoised.append([0, "NULL", [], "NA", "NA"])
        else:
            denoised.append([0, "NULL", []])

    return denoised, pvals


# ---------------------------------------------------------------------------
# Entry point
# ---------------------------------------------------------------------------

def run_denoise(cells, genotype_file, known_homozygous_barcodes=None, min_reads=20, alpha=0.05,
                trim=0.25):
    """
    Full noise-reduction pass over a genotyping run.

    1. Build the pool-wide allele background distribution from every read
       in every cell (pool_allele_distribution).
    2. Estimate the global cross-cell contamination rate (rho) from the
       valid/total read ratio of the middle cells in `genotype_file`
       (estimate_rho_from_genotype; `trim` dropped from each end),
       or, when `known_homozygous_barcodes` is given, calibrate it from those
       cells (estimate_rho_from_known_homozygous) and keep the valid/total
       estimate as a cross-check.
    3. Correct each cell's allele counts against that background/rho model
       (denoise_cell), so downstream homo/heterozygous calling (e.g.
       rank_by_group / rank_by_group_BE) sees cleaner counts.

    The original counts are preserved under cells[bc]["allele_raw"]; the
    corrected counts and per-label p-values are stored under
    cells[bc]["allele"] / cells[bc]["denoise_pvals"].

    Returns
    -------
    cells : the same dict, mutated in place.
    diagnostics : dict with "background_freq", "pool_counts", "rho",
                  "rho_method" ("valid_total" or "known_homozygous"),
                  "rho_n_cells", and "valid_total" (the
                  estimate_rho_from_genotype() result).
    """
    background_freq, pool_counts = pool_allele_distribution(cells)
    valid_total = estimate_rho_from_genotype(
        genotype_file, cells, background_freq, min_reads=min_reads, trim=trim)

    if known_homozygous_barcodes is not None:
        rho, rho_n_cells = estimate_rho_from_known_homozygous(
            cells, background_freq, known_homozygous_barcodes, min_reads=min_reads)
        rho_method = "known_homozygous"
    else:
        rho, rho_n_cells = valid_total["rho"], valid_total["n_cells"]
        rho_method = "valid_total"

    for bc in cells:
        cells[bc]["allele_raw"] = cells[bc]["allele"]
        denoised, pvals = denoise_cell(cells[bc]["allele"], background_freq, rho, alpha=alpha)
        cells[bc]["allele"] = denoised
        cells[bc]["denoise_pvals"] = pvals

    diagnostics = {
        "background_freq": background_freq,
        "pool_counts": pool_counts,
        "rho": rho,
        "rho_method": rho_method,
        "rho_n_cells": rho_n_cells,
        "valid_total": valid_total,
    }

    return cells, diagnostics


# ---------------------------------------------------------------------------
# Standalone testing against an already-computed pipeline run
# ---------------------------------------------------------------------------

def _load_genotype_column(filepath):
    """
    Read the fine-grained `Genotype` column (exact allele label, including
    size and position, e.g. "homo_SI_Out-19_125:144") from a _genotype.txt
    / _BE_genotype.txt file written by print_output()/print_output_BE()
    (scHBB_categorization.py / scHBB_base_editing.py). Unlike
    `Genotype_group`, which collapses every indel to its edit-type category
    and discards size/position, `Genotype` preserves the exact call.

    Returns dict {Cell_BC: Genotype}.
    """
    genotypes = {}
    with open(filepath) as f:
        header = f.readline().rstrip("\n").split("\t")
        genotype_idx = header.index("Genotype")
        for line in f:
            fields = line.rstrip("\n").split("\t")
            genotypes[fields[0]] = fields[genotype_idx]
    return genotypes


def load_cells_from_alleles_file(filepath, genotype_file=None):
    """
    Reconstruct a `cells` dict from a _alleles.txt / _BE_alleles.txt file
    written by print_all_alleles() (scHBB_categorization.py), so run_denoise
    can be tested against an already-completed pipeline run without
    re-aligning reads.

    _alleles.txt only carries the coarse `Genotype_group` column, so the
    fine-grained `Genotype` (with exact indel size/position) is pulled from
    `genotype_file`, the _genotype.txt / _BE_genotype.txt written by the
    same run (default: the sibling file with the same prefix,
    "_alleles.txt" -> "_genotype.txt"). If it isn't found, genotype_raw is
    left as None for every cell rather than failing outright.

    Note: on the categorization/HDR path, rank_by_group() marks the count
    of any cell it already called homozygous as the literal string "*"
    before this file is written (scHBB_categorization.py, rank_by_group).
    It does this by inserting a *reference* to the top allele's own list
    object rather than a copy, so the mutation only touches that shared
    object's count field -- its UMI list (index 2) is left intact. Since
    count == len(UMIs) everywhere upstream (one UMI appended per read
    counted), the true count is fully recoverable from the UMI list
    length; this loader does that recovery automatically. (BE mode's
    rank_by_group_BE() never masks counts, so _BE_alleles.txt files are
    unaffected either way.)

    Returns
    -------
    cells : dict {Cell_BC: {"allele": [...], "genotype_group_raw": str,
                            "genotype_raw": str or None}},
            skipping rows with no allele data (Alleles_all == "NULL").
    """
    if genotype_file is None:
        genotype_file = filepath.replace("_alleles.txt", "_genotype.txt")
    try:
        genotypes = _load_genotype_column(genotype_file)
    except FileNotFoundError:
        print(f"[scHBB_denoise] Warning: no genotype file found at "
              f"{genotype_file}; genotype_raw will be unavailable")
        genotypes = {}

    cells = {}
    with open(filepath) as f:
        next(f)  # header: Cell_BC\tGenotype_group\tAlleles_all
        for line in f:
            line = line.rstrip("\n")
            if not line:
                continue
            cell_bc, genotype_group, alleles_repr = line.split("\t", 2)
            if alleles_repr == "NULL":
                continue
            alleles = [_recover_masked_count(a) for a in ast.literal_eval(alleles_repr)]
            cells[cell_bc] = {
                "allele": alleles,
                "genotype_group_raw": genotype_group,
                "genotype_raw": genotypes.get(cell_bc),
            }
    return cells


def _recover_masked_count(entry):
    """Restore a "*"-masked count (see load_cells_from_alleles_file) from
    its still-intact UMI list length."""
    if entry[0] == "*" and len(entry) > 2:
        return [len(entry[2])] + list(entry[1:])
    return entry


def _infer_mode(cells):
    """Distinguish HDR/categorization alleles ([count,label,UMIs], len 3)
    from base-editing alleles ([count,label,UMIs,region,seq], len 5)."""
    for data in cells.values():
        for entry in data["allele"]:
            if len(entry) >= 4:
                return "be"
    return "hdr"


def load_known_homozygous(filepath, cells):
    """
    Read the contamination-rate calibration file: one entry per line, each
    either a Cell_BC (as in ALLELES_TXT, e.g. "AAACCAAAGCTATCAG-1") or a
    fine-grained Genotype label (exact size/position, e.g.
    "homo_SI_Out-19_125:144"), and mixing both is fine. A header line, if
    any, simply matches nothing.

    Returns (barcodes, n_barcode_entries, n_genotype_entries, unmatched):
    the calibration barcodes (listed cells plus every cell whose Genotype is
    listed), how many entries matched as barcodes / as genotypes, and the
    entries that matched neither.
    """
    with open(filepath) as f:
        entries = {line.strip() for line in f if line.strip()}

    genotypes_present = {data.get("genotype_raw") for data in cells.values()}
    listed_bcs = {e for e in entries if e in cells}
    listed_genotypes = {e for e in entries if e in genotypes_present}
    unmatched = entries - listed_bcs - listed_genotypes

    barcodes = listed_bcs | {bc for bc, data in cells.items()
                             if data.get("genotype_raw") in listed_genotypes}
    return sorted(barcodes), len(listed_bcs), len(listed_genotypes), sorted(unmatched)


def _write_comparison(cells, outputfile):
    with open(outputfile, "w") as f:
        f.write("Cell_BC\tGenotype_raw\tGenotype_group_raw\tGenotype_group_denoised\t"
                 "Rho_pvals\tRaw_alleles\tDenoised_alleles\n")
        for bc, data in cells.items():
            f.write("{}\t{}\t{}\t{}\t{}\t{}\t{}\n".format(
                bc,
                data.get("genotype_raw", "NA"),
                data.get("genotype_group_raw", "NA"),
                data.get("genotype_group", "NA"),
                data.get("denoise_pvals", {}),
                data.get("allele_raw", data["allele"]),
                data.get("allele_denoised", data["allele"]),
            ))


# ---------------------------------------------------------------------------
# Denoised genotype outputs (HDR/categorization mode)
# ---------------------------------------------------------------------------

def load_cell_barcodes(filepath):
    """
    Every Cell_BC in a _alleles.txt file, in file order, including rows
    with no allele data (Alleles_all == "NULL") that
    load_cells_from_alleles_file() skips -- so the denoised _genotype.txt
    lists the same cells as the original one.
    """
    with open(filepath) as f:
        next(f)  # header: Cell_BC\tGenotype_group\tAlleles_all
        return [line.split("\t", 1)[0] for line in f if line.strip()]


def _strip_cell_suffix(cell_bc):
    return cell_bc[:-2] if cell_bc.endswith("-1") else cell_bc


def denoised_output_prefix(alleles_file):
    """<prefix>_alleles.txt -> <prefix>, the prefix shared by every file of
    the same pipeline run (_genotype.txt, _genotype_distribution.png, ...)."""
    if alleles_file.endswith("_alleles.txt"):
        return alleles_file[:-len("_alleles.txt")]
    return os.path.splitext(alleles_file)[0]


def write_denoised_genotype_outputs(cells, cell_barcodes, prefix):
    """
    Write the denoised counterparts of run_class()'s outputs
    (scHBB_categorization.py), reusing its own writers unchanged:

        <prefix>_genotype_denoised.txt               (print_output)
        <prefix>_genotype_distribution_denoised.png  (distribute_genotype_groups)
        <prefix>_genotype_distribution_denoised.txt  (written alongside the .png)

    cells must already be denoised (run_denoise) and ranked (rank_by_group),
    i.e. built from the same allele lists as the Denoised_alleles column.
    cell_barcodes is the full Cell_BC list from load_cell_barcodes().

    Cell_BCs in _alleles.txt already carry the project prefix and "-1"
    suffix, so print_output() is called with project_name="" and the "-1"
    stripped from each barcode, which reproduces the original Cell_BC.

    Returns (genotype_file, figure_file).
    """
    from scHBB_categorization import print_output, genotype_group_stats
    from scHBB_visualization import distribute_genotype_groups

    cells_by_bc = {_strip_cell_suffix(bc): data for bc, data in cells.items()}
    barcodes = [_strip_cell_suffix(bc) for bc in cell_barcodes]

    genotype_file = prefix + "_genotype_denoised.txt"
    figure_file = prefix + "_genotype_distribution_denoised.png"

    print_output(cells_by_bc, barcodes, "", genotype_file)

    # Visualize the distribution of genotype groups
    genotypes = genotype_group_stats(cells_by_bc)
    distribute_genotype_groups(genotypes, figure_file)

    return genotype_file, figure_file


def run_denoise_class(alleles_file, genotype_file, known_homo_file=None, output_file=None,
                      min_reads=20, alpha=0.05, trim=0.25):
    """
    Denoise an already-genotyped run from its output files, e.g. right after
    run_class() in scHBB_pipeline.py (same steps as running this script).

    alleles_file    : _alleles.txt / _BE_alleles.txt from print_all_alleles()
    genotype_file   : _genotype.txt / _BE_genotype.txt from the same run
    known_homo_file : optional file of known homozygous Cell_BCs / Genotype
                      labels (see load_known_homozygous()); None -> rho from
                      the valid/total read ratio in genotype_file
    trim            : fraction of cells dropped from each end of the per-cell
                      rho ranking for the valid/total estimate (0.25 -> middle 50%)
    output_file     : raw-vs-denoised comparison
                      (default: <prefix>_alleles_denoised.txt)

    Returns (denoised_cells, diagnostics), as from run_denoise().
    """
    if output_file is None:
        output_file = alleles_file.replace(".txt", "_denoised.txt")

    cells = load_cells_from_alleles_file(alleles_file, genotype_file)
    print(f"[scHBB_denoise] Loaded {len(cells)} cells from {alleles_file}")

    known_bcs = None
    if known_homo_file:
        known_bcs, n_bc, n_gt, unmatched = load_known_homozygous(known_homo_file, cells)
        print(f"[scHBB_denoise] Calibration set: {len(known_bcs)} cells "
              f"({n_bc} listed barcodes, {n_gt} listed genotypes; "
              f"{len(unmatched)} entries matched neither)")
        if not known_bcs:
            print("[scHBB_denoise] Warning: no cell matched KNOWN_HOMO_FILE, so rho will be 0 "
                  "and nothing will be denoised; check its barcodes/genotypes against ALLELES_TXT")

    denoised_cells, diagnostics = run_denoise(cells, genotype_file, known_homozygous_barcodes=known_bcs,
                                              min_reads=min_reads, alpha=alpha, trim=trim)

    vt = diagnostics["valid_total"]
    print(f"[scHBB_denoise] Valid/total read ratio: {1 - vt['off_fraction']:.4f} "
          f"(off-top-2 reads: {vt['off_fraction']:.4f}) over the middle {vt['n_cells']} "
          f"of {vt['n_all_cells']} cells with >= {min_reads} reads (trim={trim} per end)")
    print(f"[scHBB_denoise] rho from valid/total estimator: {vt['rho']:.4f} "
          f"(all {vt['n_all_cells']} cells, untrimmed: {vt['rho_all_cells']:.4f})"
          + (" -- cross-check only" if diagnostics["rho_method"] == "known_homozygous" else ""))
    print(f"[scHBB_denoise] Estimated contamination rate (rho, {diagnostics['rho_method']}, "
          f"{diagnostics['rho_n_cells']} cells): {diagnostics['rho']:.4f}")
    background_df = background_distribution_to_dataframe(diagnostics["background_freq"], diagnostics["pool_counts"])
    print(background_df.to_string(index=False))

    background_fig = os.path.splitext(output_file)[0] + "_background.png"
    plot_background_distribution(background_df, background_fig)
    print(f"[scHBB_denoise] Wrote background distribution plot to {background_fig}")

    # Copy each entry: rank_by_group() masks homozygous counts as "*" in place,
    # which would otherwise also overwrite the corrected counts kept here
    for bc in denoised_cells:
        denoised_cells[bc]["allele_denoised"] = [list(a) for a in denoised_cells[bc]["allele"]]

    mode = _infer_mode(denoised_cells)
    if mode == "be":
        from scHBB_base_editing import rank_by_group_BE
        rank_by_group_BE(denoised_cells)
    else:
        from scHBB_categorization import rank_by_group
        rank_by_group(denoised_cells)
    print(f"[scHBB_denoise] Re-ranked genotypes using {mode} mode ranking")

    _write_comparison(denoised_cells, output_file)
    print(f"[scHBB_denoise] Wrote raw-vs-denoised comparison to {output_file}")

    if mode == "hdr":
        genotype_out, figure_out = write_denoised_genotype_outputs(
            denoised_cells, load_cell_barcodes(alleles_file), denoised_output_prefix(alleles_file))
        print(f"[scHBB_denoise] Wrote denoised genotypes to {genotype_out}")
        print(f"[scHBB_denoise] Wrote denoised genotype distribution to {figure_out} "
              f"and {figure_out.replace('.png', '.txt')}")
    else:
        print("[scHBB_denoise] BE mode: denoised _genotype/_genotype_distribution outputs "
              "are only produced for HDR/categorization runs")

    return denoised_cells, diagnostics


if __name__ == "__main__":
    ## Usage: python3 scHBB_denoise.py ALLELES_TXT GENOTYPE_TXT [KNOWN_HOMO_FILE|None] [OUTPUT_TSV]
    ## (see the top of this file)
    if len(sys.argv) < 3:
        sys.exit("Usage: python3 scHBB_denoise.py ALLELES_TXT GENOTYPE_TXT [KNOWN_HOMO_FILE|None] [OUTPUT_TSV]")

    alleles_file = sys.argv[1]
    genotype_file = sys.argv[2]
    known_file = sys.argv[3] if len(sys.argv) > 3 and sys.argv[3] != "None" else None
    output_file = sys.argv[4] if len(sys.argv) > 4 else None

    run_denoise_class(alleles_file, genotype_file, known_homo_file=known_file, output_file=output_file)
