import sys
import re
from collections import Counter
from scHBB_sc_mapping import read_csv
from scHBB_categorization import (
    read_sam, print_all_alleles
)
from scHBB_visualization import distribute_genotype_groups


# Maps the reference base at the on-target site to (ref_nuc, edit_nuc).
# Covers both forward-strand (A/C) and reverse-strand (T/G) cases.
_BE_REF_TO_EDIT = {
    "A": ("A", "G"),   # ABE  — forward strand
    "C": ("C", "T"),   # CBE  — forward strand
    "T": ("T", "C"),   # ABE  — reverse strand (reads show T→C)
    "G": ("G", "A"),   # CBE  — reverse strand (reads show G→A)
}


def _detect_be_type(ref_base):
    """Return (ref_nuc, edit_nuc) from the reference base at the on-target site."""
    if ref_base not in _BE_REF_TO_EDIT:
        raise ValueError(
            f"Cannot infer BE type from reference base '{ref_base}'. "
            "Expected A, C, T, or G."
        )
    return _BE_REF_TO_EDIT[ref_base]


def _seq_to_regex(seq):
    """
    Convert a type sequence to a compiled regex pattern.
    N matches any single nucleotide (A/C/G/T); all other bases are literal.
    Example: NNNTAA -> [ACGT][ACGT][ACGT]TAA
    """
    return re.compile("".join("[ACGT]" if b == "N" else b for b in seq))


# ---------------------------------------------------------------------------
# Per-read helpers
# ---------------------------------------------------------------------------

def _build_ref_to_seq_index(cigar, mstart):
    """
    Build a dict mapping 1-based genomic position -> seq character index,
    correctly accounting for all CIGAR operations.

    Consumes reference: M, D, N, =, X
    Consumes query:     M, I, S, =, X
    S advances seq but does NOT advance the reference position.
    D/N advance the reference but NOT the seq index.
    """
    ref_pos = mstart
    seq_idx = 0
    ref_to_seq = {}

    for m in re.finditer(r'(\d+)([A-Z])', cigar):
        length = int(m.group(1))
        op = m.group(2)
        if op == 'S':
            seq_idx += length
        elif op in ('M', '=', 'X'):
            for _ in range(length):
                ref_to_seq[ref_pos] = seq_idx
                ref_pos += 1
                seq_idx += 1
        elif op == 'I':
            seq_idx += length
        elif op in ('D', 'N'):
            ref_pos += length
        # H, P: consume neither — skip

    return ref_to_seq


def _base_at(seq, ref_to_seq, genomic_pos):
    """Return the base at a 1-based genomic position, or None if not covered."""
    idx = ref_to_seq.get(genomic_pos)
    return seq[idx] if idx is not None else None


def _extract_target_region(seq, mstart, cigar, guide_start, guide_end):
    """
    Extract the read sequence spanning [guide_start, guide_end] (1-based, inclusive).
    Deleted or uncovered positions are represented as '-'.
    """
    ref_to_seq = _build_ref_to_seq_index(cigar, mstart)
    return "".join(
        (seq[ref_to_seq[p]] if p in ref_to_seq else "-")
        for p in range(guide_start, guide_end + 1)
    )


# ---------------------------------------------------------------------------
# Per-read base-editing classifier
# ---------------------------------------------------------------------------

def _classify_be_read(seq, mstart, cigar, ref_seq, ref_start,
                      ref_nuc, edit_nuc, on_target_site,
                      guide_start, guide_end, special_patterns):
    """
    Classify a single read for base-editing events within the guide range.

    Classification order
    --------------------
    1. Special types (e.g. STOP): checked first by regex against the guide-range
       substring. If the alignment has gaps ('-') in that region, falls back to
       searching the full raw read (gap-free) to handle mis-alignment shifts.
    2. BE classification: only positions where ref base is not N are checked.
       N in the WT sequence means "ignore this position".

    Allele labels
    -------------
    <type_name>   - matched a special type pattern (e.g. "STOP")
    WT            - all non-N guide-range positions match reference
    BE_OT         - correct conversion at on-target only
    BE_OT_wrong   - incorrect change at on-target (not ref_nuc to edit_nuc)
    BE_BS         - correct conversion at >=1 bystander, no on-target change
    BE_OT_BS      - correct on-target + >=1 bystander conversion
    Other         - any other unexpected change within guide range

    Parameters
    ----------
    special_patterns : list of (name, compiled_regex) for non-WT types
    """
    # 1. Check special types first — search only within the guide range,
    #    not the entire read, to avoid false matches elsewhere in the read.
    ref_to_seq = _build_ref_to_seq_index(cigar, mstart)
    target_region = "".join(
        (seq[ref_to_seq[p]] if p in ref_to_seq else "-")
        for p in range(guide_start, guide_end + 1)
    )
    # If the alignment has gaps in the guide range, the target_region will
    # contain '-' characters that would prevent pattern matching. Fall back
    # to searching the full raw read sequence (gap-free) in that case.
    search_seq = seq if '-' in target_region else target_region
    for type_name, pattern in special_patterns:
        if pattern.search(search_seq):
            return type_name

    # 2. BE classification

    has_on_target = False
    has_ot_wrong = False
    has_bystander = False
    has_other = False

    for i, ref_base in enumerate(ref_seq):
        if ref_base == "N":
            continue  # N in WT = wildcard, ignore this position entirely

        genomic_pos = ref_start + i
        if not (guide_start <= genomic_pos <= guide_end):
            continue

        seq_base = _base_at(seq, ref_to_seq, genomic_pos)
        if seq_base is None or seq_base == ref_base:
            continue  # not covered by read, or matches reference

        if genomic_pos == on_target_site:
            if ref_base == ref_nuc and seq_base == edit_nuc:
                has_on_target = True
            else:
                has_ot_wrong = True
        elif ref_base == ref_nuc and seq_base == edit_nuc:
            has_bystander = True
        else:
            has_other = True

    if has_on_target and has_bystander:
        return "BE_OT_BS"
    if has_on_target:
        return "BE_OT"
    if has_ot_wrong:
        return "BE_OT_wrong"
    if has_bystander:
        return "BE_BS"
    if has_other:
        return "Other"
    return "WT"


# ---------------------------------------------------------------------------
# Main per-cell classification
# ---------------------------------------------------------------------------

def classify_base_editing(sams, cutsite,
                           ref_nuc, edit_nuc,
                           on_target_site, guide_start, guide_end,
                           ref_seq, ref_start, special_patterns):
    """
    Classify all reads per cell barcode for base-editing events.

    SNV classification is confined to [guide_start, guide_end].
    INDEL classification uses cutsite as the anchor (full-transcript scope).
    Special type patterns (non-WT) are checked before BE classification.

    Fills sams[bc]["allele"] with [count, label, UMI_list] entries.
    Labels: WT | BE_OT | BE_OT_wrong | BE_BS | BE_OT_BS | Other |
            <special_type> | SI_In* | SI_Out* | LD-* | LI+*
    """

    def _inframe(n):
        return "SI_In" if n % 3 == 0 else "SI_Out"

    def _acc(d, key, umi, region, full_seq):
        if key not in d:
            d[key] = [0, [], [], []]   # count, UMIs, target_regions, full_seqs
        d[key][0] += 1
        d[key][1].append(umi)
        d[key][2].append(region)
        d[key][3].append(full_seq)

    def _most_common(lst):
        return Counter(lst).most_common(1)[0][0] if lst else "NA"

    for bc, value in sams.items():
        be_counts = {}
        si_types = {}
        l_types = {}
        n_seen = {}

        for read in value["reads"]:
            mstart = int(read[0])
            cigar = read[1]
            seq = read[2]
            umi = read[3]

            region = _extract_target_region(seq, mstart, cigar, guide_start, guide_end)

            # ---- INDEL branch (classification is cutsite-based) ----
            if re.search(r'[NDI]', cigar):
                ops = [(int(ln), op) for ln, op in re.findall(r'(\d+)([A-Z])', cigar)]

                classified = False
                for i, (length, op) in enumerate(ops):
                    if op == "N":
                        cp_end = mstart
                        for j in range(i + 1):
                            if ops[j][1] not in ("S", "I"):
                                cp_end += ops[j][0]
                        cp_start = cp_end - length

                        key_n = f"N-{length}"
                        if key_n not in n_seen:
                            n_seen[key_n] = [cp_start, cp_end]
                        elif abs(n_seen[key_n][0] - cp_start) <= 10:
                            cp_start, cp_end = n_seen[key_n]

                        if length >= 50:
                            _acc(l_types, f"LD-{length}_{cp_start}:{cp_end}", umi, region, seq)
                        else:
                            _acc(si_types, f"-{length}_{cp_start}:{cp_end}", umi, region, seq)
                        classified = True
                        break

                    elif op in ("D", "I"):
                        cp_end = mstart
                        for j in range(i + 1):
                            if ops[j][1] not in ("S", "I"):
                                cp_end += ops[j][0]
                        cp_start = cp_end - length if op == "D" else cp_end

                        if cp_start <= cutsite + 5 and cp_end >= cutsite - 5:
                            if op == "I" and length >= 50:
                                _acc(l_types, f"LI+{length}_{cp_start}:{cp_end}", umi, region, seq)
                            else:
                                sign = "-" if op == "D" else "+"
                                _acc(si_types, f"{sign}{length}_{cp_start}:{cp_end}", umi, region, seq)
                            classified = True
                            break

                if not classified:
                    label = _classify_be_read(seq, mstart, cigar, ref_seq,
                                              ref_start, ref_nuc, edit_nuc,
                                              on_target_site,
                                              guide_start, guide_end,
                                              special_patterns)
                    _acc(be_counts, label, umi, region, seq)

            else:
                # ---- No INDEL: classify for base editing ----
                label = _classify_be_read(seq, mstart, cigar, ref_seq,
                                          ref_start, ref_nuc, edit_nuc,
                                          on_target_site,
                                          guide_start, guide_end,
                                          special_patterns)
                _acc(be_counts, label, umi, region, seq)

        # Assemble allele list: [count, label, UMIs, target_region, full_read]
        sams[bc]["allele"] = []
        for label, (cnt, umis, regions, seqs) in be_counts.items():
            sams[bc]["allele"].append([cnt, label, umis, _most_common(regions), _most_common(seqs)])

        for pat, (cnt, umis, regions, seqs) in si_types.items():
            n = int(re.split(r'_', re.split(r'[+\-]', pat)[1])[0])
            sams[bc]["allele"].append([cnt, _inframe(n) + pat, umis, _most_common(regions), _most_common(seqs)])

        for pat, (cnt, umis, regions, seqs) in l_types.items():
            sams[bc]["allele"].append([cnt, pat, umis, _most_common(regions), _most_common(seqs)])

    return sams


# ---------------------------------------------------------------------------
# Bi-allelic genotyping (BE-aware)
# ---------------------------------------------------------------------------

def rank_by_group_BE(cells, min_reads=20):
    """
    Assign homo/hetero/NULL/doublet genotype per cell for base-editing data.

    Mirrors rank_by_group from scHBB_categorization with two differences:
    - Pads allele list to >=2 entries (cells with a single allele type would
      otherwise crash on index [1]).
    - No homo-allele duplication (that logic is HDR-specific).
    """
    cells_to_remove = []

    for sc in cells:
        cells[sc]["genotype"] = ""

        alleles = sorted(cells[sc]["allele"], reverse=True)
        while len(alleles) < 2:
            alleles.append([0, "NULL", [], "NA", "NA"])
        cells[sc]["allele"] = alleles

        count_1st = alleles[0][0]
        count_2nd = alleles[1][0]
        extra = sum(a[0] for a in alleles[2:])
        valid_total = count_1st + count_2nd
        total_counts = valid_total + extra

        cells[sc]["total_count"] = total_counts
        cells[sc]["total_valid_count"] = valid_total

        if total_counts == 0:
            cells_to_remove.append(sc)
            continue

        # for TRAC
        if valid_total < min_reads:
            cells[sc]["genotype"] = "NULL/NULL"
        elif count_2nd < 10 and count_2nd < 0.2 * count_1st:  # default = 10
            cells[sc]["genotype"] = "homo_" + alleles[0][1]
        elif count_2nd < 0.1 * count_1st:
            cells[sc]["genotype"] = "homo_" + alleles[0][1]
        else:
            names = sorted([alleles[0][1], alleles[1][1]])
            cells[sc]["genotype"] = names[0] + "/" + names[1]
            for a in alleles[2:]:
                if a[0] >= 0.1 * total_counts and a[0] >= 0.3 * count_2nd:
                    cells[sc]["genotype"] = "doublet"
                    break

        # Genotype group: strip INDEL size info, keep type prefix only
        gt = cells[sc]["genotype"]
        if re.search(r"SI|LD|LI", gt):
            if re.search("homo", gt):
                cells[sc]["genotype_group"] = re.split(r'[+\-]', gt)[0]
            else:
                parts = gt.split("/")
                cells[sc]["genotype_group"] = (
                    re.split(r'[+\-]', parts[0])[0] + "/" +
                    re.split(r'[+\-]', parts[1])[0]
                )
        else:
            cells[sc]["genotype_group"] = gt

    for sc in cells_to_remove:
        del cells[sc]

    return cells


# ---------------------------------------------------------------------------
# Stats and output
# ---------------------------------------------------------------------------

def _genotype_stats_from_barcodes(cells, barcodes, min_reads=20, rare_cutoff=5):
    """
    Count genotype_group labels using the same logic as print_output_BE,
    so the distribution figure matches the genotype text file exactly.
    Barcodes absent from cells → NULL/NULL.
    Cells with too few reads  → NULL/NULL.
    Groups with fewer than rare_cutoff cells → Rare (in returned counts).

    Returns (counts_dict, rare_groups_set).
    """
    counts = {}
    for barcode in barcodes:
        if barcode not in cells:
            group = "NULL/NULL"
        elif cells[barcode]["total_valid_count"] < min_reads:
            group = "NULL/NULL"
        else:
            group = cells[barcode]["genotype_group"]
        counts[group] = counts.get(group, 0) + 1

    rare_groups = {g for g, n in counts.items() if n < rare_cutoff and g != "NULL/NULL"}
    if rare_groups:
        rare_total = sum(counts.pop(g) for g in rare_groups)
        counts["Rare"] = counts.get("Rare", 0) + rare_total

    return counts, rare_groups

def print_output_BE(cells, barcodes, project_name, outputfile, min_reads=20, rare_groups=None):
    """
    Write per-cell genotype table with an extra Target_region column.
    Target_region_1 / Target_region_2 are the most common guide-range
    sequences observed across reads supporting each allele.
    """
    with open(outputfile, 'w') as f:
        f.write("Cell_BC\tAllele_1\tCount_1\tPercent_1\t"
                "Allele_2\tCount_2\tPercent_2\t"
                "Total_valid_count\tTotal_count\t"
                "Genotype\tGenotype_group\t"
                "Target_region_1\tTarget_region_2\t"
                "Read_1\tRead_2\n")

        for barcode in barcodes:
            cell_id = project_name + barcode + "-1"

            if barcode not in cells:
                f.write(f"{cell_id}\tNULL\t0\tNULL\tNULL\t0\t0\t0\t0\t"
                        f"NULL/NULL\tNULL/NULL\tNA\tNA\tNA\tNA\n")
                continue

            cell = cells[barcode]
            if cell["total_valid_count"] < min_reads:
                f.write(f"{cell_id}\tNULL\t0\tNULL\tNULL\t0\t0\t0\t0\t"
                        f"NULL/NULL\tNULL/NULL\tNA\tNA\tNA\tNA\n")
                continue

            a1, a2 = cell["allele"][0], cell["allele"][1]
            tv = cell["total_valid_count"]
            tc = cell["total_count"]
            gt = cell["genotype"]
            gg = "Rare" if (rare_groups and cell["genotype_group"] in rare_groups) else cell["genotype_group"]
            tr1 = a1[3] if len(a1) > 3 else "NA"
            tr2 = a2[3] if len(a2) > 3 else "NA"
            rd1 = a1[4] if len(a1) > 4 else "NA"
            rd2 = a2[4] if len(a2) > 4 else "NA"

            if a1[0] == "*" or a1[0] == 0:
                pct1, pct2 = "*", "*"
            else:
                pct1 = round(a1[0] / tv, 2)
                pct2 = round(a2[0] / tv, 2) if a2[0] else 0

            f.write(f"{cell_id}\t{a1[1]}\t{a1[0]}\t{pct1}\t"
                    f"{a2[1]}\t{a2[0]}\t{pct2}\t"
                    f"{tv}\t{tc}\t{gt}\t{gg}\t"
                    f"{tr1}\t{tr2}\t{rd1}\t{rd2}\n")


# ---------------------------------------------------------------------------
# Entry point
# ---------------------------------------------------------------------------

def run_class_base_editing(sam, bc, project_name,
                            types, cutsite, guide_range, on_target_site,
                            min_reads=20):
    """
    Full base-editing genotyping pipeline.

    Usage
    -----
    python scHBB_base_editing.py SAM BC PROJECT TYPES CUTSITE GUIDE_RANGE ON_TARGET_SITE [MIN_READS]

    Parameters
    ----------
    sam            : path to aligned SAM file
    bc             : path to barcode CSV (or "None" for clonal mode)
    project_name   : prefix added to output cell barcodes
    types          : comma-separated "NAME_SEQUENCE" entries.
                     Must include "WT_<sequence>" as the reference (anchored
                     at guide_start). Additional entries define named allele
                     types detected by sequence matching before BE calling.
                     N in any sequence matches any single nucleotide (A/C/G/T).
                     Example: "WT_AGATAGTTAAGTGGGATCGA,STOP_NNNNNNNNNNNTAANNNNNN"
    cutsite        : 1-based genomic position used as INDEL anchor
    guide_range    : "start:end" — 1-based genomic span of the protospacer;
                     SNV analysis is restricted to this window.
    on_target_site : 1-based genomic position of the intended edit site.
                     BE type is auto-detected from the non-N reference base
                     here (A->G, C->T, T->C, G->A). Bystander sites are all
                     other same-type editable non-N bases within guide_range.

    Example
    -------
    python scHBB_base_editing.py aligned.sam barcodes.csv MyProject \\
        "WT_AGATAGTTAAGTGGGATCGA,STOP_NNNNNNNNNNNTAANNNNNN" 140 138:157 148
    """
    cutsite = int(cutsite)
    on_target_site = int(on_target_site)
    guide_start = int(guide_range.split(":")[0])
    guide_end = int(guide_range.split(":")[1])
    ref_start = guide_start   # WT sequence is anchored at guide start

    # Parse types — skip empty entries (e.g. from trailing commas).
    # Duplicate names are merged: all their sequences become alternatives
    # in one regex (e.g. STOP_TAA + STOP_TGA → STOP matches either).
    types_dict = {}   # name -> list of sequences
    for entry in types.split(","):
        entry = entry.strip()
        if not entry:
            continue
        if "_" not in entry:
            raise ValueError(
                f"Invalid types entry '{entry}': expected 'NAME_SEQUENCE' format."
            )
        name, seq = entry.split("_", 1)
        types_dict.setdefault(name, []).append(seq.upper())

    ref_seq = types_dict.get("WT", [""])[0]
    if not ref_seq:
        raise ValueError("'types' must include a 'WT_<sequence>' entry.")

    # Build compiled regex patterns for all non-WT types (N = any nucleotide).
    # Multiple sequences under the same name are joined with | (OR).
    special_patterns = [
        (name, re.compile("|".join(_seq_to_regex(s).pattern for s in seqs)))
        for name, seqs in types_dict.items()
        if name != "WT"
    ]

    # Auto-detect BE type from the first non-N reference base at on_target_site
    ot_idx = on_target_site - ref_start
    if not (0 <= ot_idx < len(ref_seq)):
        raise ValueError(
            f"on_target_site {on_target_site} is outside the WT sequence "
            f"(guide_range {guide_range}, ref_start {ref_start})."
        )
    ot_base = ref_seq[ot_idx]
    if ot_base == "N":
        raise ValueError(
            f"on_target_site {on_target_site} is an N in the WT sequence. "
            "Provide the actual reference base at the edit site."
        )
    ref_nuc, edit_nuc = _detect_be_type(ot_base)

    # Load reads and barcodes
    sams = read_sam(sam, {})
    BCs = read_csv(bc)

    # Classify
    ungenotyped = classify_base_editing(
        sams, cutsite,
        ref_nuc, edit_nuc,
        on_target_site, guide_start, guide_end,
        ref_seq, ref_start, special_patterns
    )
    min_reads = int(min_reads)
    genotyped = rank_by_group_BE(ungenotyped, min_reads=min_reads)

    # Output
    out_gt = sam.replace("_aligned.sam", "_BE_genotype.txt")
    out_allele = sam.replace("_aligned.sam", "_BE_alleles.txt")
    out_fig = sam.replace("_aligned.sam", "_BE_genotype_distribution.png")

    genotypes, rare_groups = _genotype_stats_from_barcodes(genotyped, BCs, min_reads=min_reads) if BCs is not None else ({}, set())

    if BCs is not None:
        print_output_BE(genotyped, BCs, project_name, out_gt, min_reads=min_reads, rare_groups=rare_groups)
        print_all_alleles(genotyped, BCs, project_name, out_allele)

    distribute_genotype_groups(genotypes, out_fig)


if __name__ == "__main__":
    run_class_base_editing(*sys.argv[1:])
