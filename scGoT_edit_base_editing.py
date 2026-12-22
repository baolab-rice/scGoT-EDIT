import os
import sys
import re
from collections import Counter
import matplotlib.pyplot as plt
from scGoT_edit_sc_mapping import read_csv
from scGoT_edit_categorization import read_sam, print_all_alleles, read_reference
from scGoT_edit_visualization import distribute_genotype_groups

### Usage: python3 scGoT_edit_base_editing.py SAM scBC PROJECT TYPES CUTSITE GUIDE_RANGE ON_TARGET_SITE [MIN_READS] [REFERENCE]

complement = {"A":"T", "C":"G", "G":"C", "T":"A", "N":"N"}
edit_nucs = {"A":"G", "C":"T", "T":"C", "G":"A"}

def ref_to_seq_index(cigar, mstart):

    ref_to_seq = {}
    ref_pos = mstart
    seq_pos = 0
    for length, op in re.findall(r'(\d+)([A-Z])', cigar):
        if op in ("M", "=", "X"):
            for i in range(int(length)):
                ref_to_seq[ref_pos] = seq_pos
                ref_pos += 1
                seq_pos += 1
        elif op in ("S", "I"):
            seq_pos += int(length)
        elif op in ("D", "N"):
            ref_pos += int(length)

    return ref_to_seq

def _extract_target_region(seq, mstart, cigar, guide_start, guide_end):

    ref_to_seq = ref_to_seq_index(cigar, mstart)
    region = ""
    for pos in range(guide_start, guide_end + 1):
        if pos in ref_to_seq:
            region += seq[ref_to_seq[pos]]
        else:
            region += "-"

    return region

def parse_BE_inputs(types, guide_range, on_target_site, be_tool=None):

    if on_target_site in (None, False, "", "False", "None"):
        on_target_site = None
    else:
        on_target_site = int(on_target_site)
    guide_start = int(guide_range.split(":")[0])
    guide_end = int(guide_range.split(":")[1])

    types_dict = {}
    for Type in types.split(','):
        Type = Type.strip()
        if Type == "":
            continue
        if "_" not in Type:
            raise ValueError("Invalid types entry '{}': expected 'NAME_SEQUENCE' format.".format(Type))
        name, seq = Type.split("_", 1)
        if name not in types_dict:
            types_dict[name] = [seq.upper()]
        else:
            types_dict[name].append(seq.upper())

    if "WT" not in types_dict or types_dict["WT"][0] == "":
        raise ValueError("'types' must include a 'WT_<sequence>' entry.")
    ref_seq = types_dict["WT"][0]

    special_patterns = []
    for name in types_dict:
        if name != "WT":
            special_patterns.append((name, re.compile("|".join(types_dict[name]).replace("N", "[ACGT]"))))

    ot_base = None
    if on_target_site != None:
        if on_target_site < guide_start or on_target_site >= guide_start + len(ref_seq):
            raise ValueError("on_target_site {} is outside the WT sequence (guide_range {}, ref_start {}).".format(on_target_site, guide_range, guide_start))
        ot_base = ref_seq[on_target_site - guide_start]
        if ot_base == "N":
            raise ValueError("on_target_site {} is an N in the WT sequence. Provide the actual reference base at the edit site.".format(on_target_site))

    if be_tool:
        tokens = str(be_tool).upper().replace("_", " ").split()
        if tokens[0] not in ("CBE", "ABE") or any(t not in ("REVERSE", "REV") for t in tokens[1:]):
            raise ValueError("Invalid base editing tool '{}': expected 'CBE' or 'ABE', optionally followed by 'reverse'.".format(be_tool))
        ref_nuc = {"CBE":"C", "ABE":"A"}[tokens[0]]
        if len(tokens) > 1:
            ref_nuc = complement[ref_nuc]
        if ot_base != None and ot_base != ref_nuc:
            raise ValueError("on_target_site {} is '{}' in the WT sequence, but base editing tool '{}' edits '{}' on the reference strand. Check -bet (forward vs reverse) and -on.".format(on_target_site, ot_base, be_tool, ref_nuc))
    elif ot_base != None:
        if ot_base not in edit_nucs:
            raise ValueError("Cannot infer BE type from reference base '{}'. Expected A, C, T, or G.".format(ot_base))
        ref_nuc = ot_base
    else:
        raise ValueError("Provide the base editing tool (-bet) or the on-target site (-on).")
    edit_nuc = edit_nucs[ref_nuc]

    return ref_seq, guide_start, guide_end, on_target_site, ref_nuc, edit_nuc, special_patterns

def editable_sites(ref_seq, ref_nuc, guide_start, guide_end):

    sites = []
    for i in range(len(ref_seq)):
        pos = guide_start + i
        if ref_seq[i] == ref_nuc and pos <= guide_end:
            if ref_nuc in ("T", "G"):
                sites.append((complement[ref_nuc] + str(guide_end - pos + 1), pos))
            else:
                sites.append((ref_nuc + str(pos - guide_start + 1), pos))

    return sorted(sites, key = lambda x: int(x[0][1:]))

def classify_base_editing(sams, cutsite, ref_seq, guide_start, guide_end, on_target_site, ref_nuc, edit_nuc, special_patterns, reference=None, sites=None, prefix=None):

    SNP_types = {}
    if reference == None:
        print("[scGoT-edit Genotyping][Note: no reference given; reads not matching -t stay Other, not called SNP.]")
    else:
        ref_pattern = reference[guide_start - 1:guide_end]

    def SNP(pattern):
        if pattern != "Other" or reference == None or re.search("[-N]", region):
            return pattern
        if region not in SNP_types:
            diffs = [str(guide_start + i) + b + ">" + a for i, (a, b) in enumerate(zip(region, ref_pattern)) if a != b and ref_seq[i:i + 1] != "N"]
            if diffs == []:
                SNP_types[region] = "Other"
            else:
                SNP_types[region] = "SNP_" + "_".join(diffs)
        return SNP_types[region]

    def BE_type():
        ref_to_seq = ref_to_seq_index(cigar, mstart)

        if prefix != None:
            converted = ""
            for site, pos in sites:
                if pos in ref_to_seq and seq[ref_to_seq[pos]] == edit_nuc:
                    converted += site
            if converted != "":
                return prefix + "_" + converted

        search_seq = region
        if "-" in region:
            search_seq = seq
        for name, pattern in special_patterns:
            if pattern.search(search_seq):
                return name

        on_target = False
        on_target_wrong = False
        bystander = False
        other = False
        for i in range(len(ref_seq)):
            pos = guide_start + i
            if ref_seq[i] == "N" or pos > guide_end or pos not in ref_to_seq:
                continue
            base = seq[ref_to_seq[pos]]
            if base == ref_seq[i]:
                continue
            if pos == on_target_site:
                if ref_seq[i] == ref_nuc and base == edit_nuc:
                    on_target = True
                else:
                    on_target_wrong = True
            elif ref_seq[i] == ref_nuc and base == edit_nuc:
                bystander = True
            else:
                other = True

        if on_target and bystander:
            return "BE_OT_BS"
        if on_target:
            return "BE_OT"
        if on_target_wrong:
            return "BE_OT_wrong"
        if bystander:
            return "BE_BS"
        if other:
            return "Other"
        return "WT"

    def In_and_Out(num):
        if num % 3 == 0:
            return "SI_In"
        else:
            return "SI_Out"

    for key1,value in sams.items():
        types = {}
        N_types = {}

        for read in value["reads"]:
            mstart = int(read[0])
            cigar = read[1]
            seq = read[2]
            UMI = read[3]
            region = _extract_target_region(seq, mstart, cigar, guide_start, guide_end)

            pattern = None
            poses = [(int(length), op) for length, op in re.findall(r'(\d+)([A-Z])', cigar)]
            for i in range(len(poses)):
                length, op = poses[i]
                if op not in ("N", "D", "I"):
                    continue
                cutpos_post = mstart
                for j in range(i + 1):
                    if poses[j][1] not in ("S", "I"):
                        cutpos_post += poses[j][0]
                cutpos_pre = cutpos_post - length
                if op == "I":
                    cutpos_pre = cutpos_post

                if op == "N":
                    N_pattern = "N-" + str(length)
                    if N_pattern not in N_types:
                        N_types[N_pattern] = [cutpos_pre, cutpos_post]
                    elif abs(N_types[N_pattern][0] - cutpos_pre) <= 10:
                        cutpos_pre, cutpos_post = N_types[N_pattern]
                    if length >= 50:
                        pattern = "LD-{}_{}:{}".format(length, cutpos_pre, cutpos_post)
                    else:
                        pattern = In_and_Out(length) + "-{}_{}:{}".format(length, cutpos_pre, cutpos_post)
                    break
                elif cutpos_pre <= cutsite + 5 and cutpos_post >= cutsite - 5:
                    if op == "D":
                        pattern = In_and_Out(length) + "-{}_{}:{}".format(length, cutpos_pre, cutpos_post)
                    elif length >= 50:
                        pattern = "LI+{}_{}:{}".format(length, cutpos_pre, cutpos_post)
                    else:
                        pattern = In_and_Out(length) + "+{}_{}:{}".format(length, cutpos_pre, cutpos_post)
                    break
            if pattern == None:
                pattern = SNP(BE_type())

            if pattern not in types:
                types[pattern] = [0,[],[],[]]
            types[pattern][0] += 1
            types[pattern][1].append(UMI)
            types[pattern][2].append(region)
            types[pattern][3].append(seq)

        sams[key1]["allele"] = []
        for pattern in types:
            count, UMIs, regions, seqs = types[pattern]
            sams[key1]["allele"].append([count, pattern, UMIs, Counter(regions).most_common(1)[0][0], Counter(seqs).most_common(1)[0][0]])

    return sams

def rank_by_group_BE(cells, min_reads=20):

    cells_to_remove = []
    for sc in cells:

        cells[sc]["genotype"] = ""

        alleles_and_counts = sorted(cells[sc]["allele"],reverse=True)
        while len(alleles_and_counts) < 2:
            alleles_and_counts.append([0, "NULL", [], "NA", "NA"])
        cells[sc]["allele"] = alleles_and_counts

        extra_alleles = 0
        for i in range(2,len(alleles_and_counts)):
            extra_alleles += alleles_and_counts[i][0]
        valid_alleles = alleles_and_counts[0][0] + alleles_and_counts[1][0]
        total_counts = extra_alleles + alleles_and_counts[0][0] + alleles_and_counts[1][0]
        cells[sc]["total_count"] = total_counts
        cells[sc]["total_valid_count"] = valid_alleles

        count_1st = alleles_and_counts[0][0]
        count_2nd = alleles_and_counts[1][0]

        if total_counts == 0:
            cells_to_remove.append(sc)
            continue

        # for TRAC
        if valid_alleles < min_reads:
            cells[sc]["genotype"] = "NULL/NULL"
        elif count_2nd < 10 and count_2nd < 0.2 * count_1st:  # default = 10
            cells[sc]["genotype"] = "mono_" + alleles_and_counts[0][1]
        elif count_2nd < 0.1 * count_1st:
            cells[sc]["genotype"] = "mono_" + alleles_and_counts[0][1]
        else:
            names = sorted([alleles_and_counts[0][1],alleles_and_counts[1][1]])
            cells[sc]["genotype"] = names[0] + "/" + names[1]
            for i in range(2,len(alleles_and_counts)):
                if alleles_and_counts[i][0] >= 0.1 * total_counts and alleles_and_counts[i][0] >= 0.3 * count_2nd:
                    cells[sc]["genotype"] = "doublet"
                    break

        if re.search("SI|LD|LI", cells[sc]["genotype"]):

            if re.search("mono", cells[sc]["genotype"]):
                cells[sc]["genotype_group"] = re.split(r'[\+\-]',cells[sc]["genotype"])[0]
            else:
                cells[sc]["genotype_group"] = re.split(r'[\+\-]',cells[sc]["genotype"].split("/")[0])[0] + "/" + re.split(r'[\+\-]',cells[sc]["genotype"].split("/")[1])[0]
        else:
            cells[sc]["genotype_group"] = cells[sc]["genotype"]

        cells[sc]["genotype_group"] = re.sub(r"SNP_\d+[A-Z]>[^/]*", "SNP", cells[sc]["genotype_group"])

    for sc in cells_to_remove:
        del cells[sc]

    return cells

def _genotype_stats_from_barcodes(cells, barcodes, min_reads=20, rare_cutoff=5):

    genotypes = {}
    for barcode in barcodes:
        if barcode not in cells or cells[barcode]["total_valid_count"] < min_reads:
            genotype_group = "NULL/NULL"
        else:
            genotype_group = cells[barcode]["genotype_group"]
        if genotype_group not in genotypes:
            genotypes[genotype_group] = 1
        else:
            genotypes[genotype_group] += 1

    rare_groups = [x for x in genotypes if genotypes[x] < rare_cutoff and x != "NULL/NULL"]
    if rare_groups != []:
        rare_counts = 0
        for genotype_group in rare_groups:
            rare_counts += genotypes.pop(genotype_group)
        if "Rare" not in genotypes:
            genotypes["Rare"] = rare_counts
        else:
            genotypes["Rare"] += rare_counts

    return genotypes, rare_groups

def print_output_BE(cells, barcodes, project_name, outputfile, min_reads=20, rare_groups=None):

    f = open(outputfile,'w')

    f.write("Cell_BC\tAllele_1\tCount_1\tPercent_1\tAllele_2\tCount_2\tPercent_2\tTotal_valid_count\tTotal_count\tGenotype\tGenotype_group\tTarget_region_1\tTarget_region_2\tRead_1\tRead_2\n")
    for barcode in barcodes:
        if barcode not in cells.keys() or cells[barcode]["total_valid_count"] < min_reads:
            f.write("{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\n".format(project_name + barcode + "-1","NULL",0,"NULL","NULL",0,0,0,0,"NULL/NULL","NULL/NULL","NA","NA","NA","NA"))
        else:
            allele_1 = cells[barcode]["allele"][0] + ["NA", "NA"]
            allele_2 = cells[barcode]["allele"][1] + ["NA", "NA"]

            if allele_1[0] == "*" or allele_1[0] == 0:
                percent_1 = "*"
                percent_2 = "*"
            else:
                percent_1 = round(allele_1[0]/cells[barcode]["total_valid_count"],2)
                percent_2 = 0
                if allele_2[0]:
                    percent_2 = round(allele_2[0]/cells[barcode]["total_valid_count"],2)

            genotype_group = cells[barcode]["genotype_group"]
            if rare_groups and genotype_group in rare_groups:
                genotype_group = "Rare"

            f.write("{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\n".format(project_name + barcode + "-1", \
                                                allele_1[1], allele_1[0], percent_1, \
                                                allele_2[1], allele_2[0], percent_2, \
                                                cells[barcode]["total_valid_count"],cells[barcode]["total_count"],\
                                                cells[barcode]["genotype"],genotype_group, \
                                                allele_1[3], allele_2[3], allele_1[4], allele_2[4]))
    f.close()

def conversion_frequency(genotype_file, prefix, sites):

    counts = {}
    for site, pos in sites:
        counts[site] = 0
    cell_num = 0

    with open(genotype_file,'r') as f:
        genotype_index = next(f).rstrip("\n").split('\t').index("Genotype")
        for line in f:
            genotype = line.rstrip("\n").split('\t')[genotype_index]
            if genotype in ("NULL/NULL", "doublet"):
                continue
            cell_num += 1

            converted = []
            for allele in re.sub("^mono_", "", genotype).split("/"):
                if allele.startswith(prefix + "_"):
                    converted += re.findall(r'[ACGT]\d+', allele[len(prefix) + 1:])
            for site in set(converted):
                if site in counts:
                    counts[site] += 1

    rows = []
    for site, pos in sites:
        percent = 0.0
        if cell_num > 0:
            percent = 100 * counts[site] / cell_num
        rows.append((site, pos, counts[site], percent))

    return rows, cell_num

def print_conversion_frequency(rows, cell_num, ref_nuc, edit_nuc, outputfile):

    f = open(outputfile,'w')

    f.write("Site\tGenomic_pos\tConversion\tCells_converted\tCells_genotyped\tPercent\n")
    for site, pos, count, percent in rows:
        f.write("{}\t{}\t{}>{}\t{}\t{}\t{}\n".format(site, pos, ref_nuc, edit_nuc, count, cell_num, round(percent, 3)))
    f.close()

def plot_conversion_frequency(rows, guide_seq, sites, ref_nuc, edit_nuc, figname):

    site_ref = ref_nuc
    if sites:
        site_ref = sites[0][0][0]
    site_edit = edit_nuc
    if ref_nuc in ("T", "G"):
        site_edit = complement[edit_nuc]
    site_numbers = [int(site[1:]) for site, pos in sites]

    fig = plt.figure(figsize=(max(5, 1.1 * len(rows) + 2), 4.2))
    seq_ax = fig.add_axes([0.12, 0.84, 0.84, 0.12])
    ax = fig.add_axes([0.12, 0.17, 0.84, 0.6])

    seq_ax.set_xlim(0, len(guide_seq))
    seq_ax.set_ylim(0, 1)
    seq_ax.axis("off")
    for i in range(len(guide_seq)):
        color = "#0b0b0b"
        fontweight = "normal"
        if i + 1 in site_numbers:
            color = "#2a78d6"
            fontweight = "bold"
        seq_ax.text(i + 0.5, 0.25, guide_seq[i], ha="center", va="center", family="monospace", fontsize=12, color=color, fontweight=fontweight)
        seq_ax.text(i + 0.5, 0.85, str(i + 1), ha="center", va="center", fontsize=7, color="#52514e")
    seq_ax.text(-0.3, 0.25, "5'", ha="right", va="center", fontsize=10, color="#52514e")
    seq_ax.text(len(guide_seq) + 0.3, 0.25, "3'", ha="left", va="center", fontsize=10, color="#52514e")

    x = range(len(rows))
    percents = [row[3] for row in rows]
    ax.bar(x, percents, width=0.55, color="#2a78d6", zorder=2)
    ymax = 1
    if percents and max(percents) > 0:
        ymax = max(percents)
    ax.set_ylim(0, ymax * 1.2)
    for i in x:
        ax.text(i, percents[i] + ymax * 0.02, "{:.1f}".format(percents[i]), ha="center", va="bottom", fontsize=9, color="#0b0b0b")

    ax.set_xticks(list(x))
    ax.set_xticklabels(["{}\n{}".format(row[0], row[1]) for row in rows], fontsize=9, color="#0b0b0b")
    ax.set_ylabel("Cells with {}→{} (%)".format(site_ref, site_edit), fontsize=10, color="#0b0b0b")
    ax.tick_params(axis="y", labelsize=9, colors="#52514e")
    ax.tick_params(axis="x", length=0)
    ax.grid(axis="y", color="#e6e5e1", linewidth=0.8, zorder=0)
    for side in ("top", "right", "left"):
        ax.spines[side].set_visible(False)
    ax.spines["bottom"].set_color("#52514e")

    fig.savefig(figname, dpi=300)
    plt.close(fig)

def run_conversion_frequency(genotype_file, prefix, types, guide_range, on_target_site, be_tool=None):

    ref_seq, guide_start, guide_end, on_target_site, ref_nuc, edit_nuc, special_patterns = parse_BE_inputs(types, guide_range, on_target_site, be_tool)
    sites = editable_sites(ref_seq, ref_nuc, guide_start, guide_end)
    guide_seq = ref_seq[:guide_end - guide_start + 1]
    if ref_nuc in ("T", "G"):
        guide_seq = "".join([complement.get(b, b) for b in reversed(guide_seq)])

    rows, cell_num = conversion_frequency(genotype_file, prefix, sites)

    output_filename = genotype_file.replace("_genotype", "_conversion_frequency")
    output_figurename = os.path.splitext(output_filename)[0] + ".png"
    print_conversion_frequency(rows, cell_num, ref_nuc, edit_nuc, output_filename)
    plot_conversion_frequency(rows, guide_seq, sites, ref_nuc, edit_nuc, output_figurename)

    return output_filename, output_figurename

def run_class_base_editing(sam, bc, project_name, types, cutsite, guide_range, on_target_site, min_reads=20, reference=None, prefix=None, be_tool=None):

    cutsite = int(cutsite)
    min_reads = int(min_reads)
    ref_seq, guide_start, guide_end, on_target_site, ref_nuc, edit_nuc, special_patterns = parse_BE_inputs(types, guide_range, on_target_site, be_tool)
    sites = editable_sites(ref_seq, ref_nuc, guide_start, guide_end)

    sams = read_sam(sam, {})
    BCs = read_csv(bc)

    ungenotyped_cells = classify_base_editing(sams, cutsite, ref_seq, guide_start, guide_end, on_target_site, ref_nuc, edit_nuc, special_patterns, \
                                              reference=read_reference(reference), sites=sites, prefix=prefix)
    genotyped_cells = rank_by_group_BE(ungenotyped_cells, min_reads=min_reads)

    mode_suffix = "_BE"
    if prefix != None:
        mode_suffix = "_BEcom"
    output_filename = sam.replace("_aligned.sam", mode_suffix + "_genotype.txt")
    output_alleles_filename = sam.replace("_aligned.sam", mode_suffix + "_alleles.txt")
    output_figurename = sam.replace("_aligned.sam", mode_suffix + "_genotype_distribution.png")

    genotypes = {}
    if BCs != None:
        genotypes, rare_groups = _genotype_stats_from_barcodes(genotyped_cells, BCs, min_reads=min_reads)
        print_output_BE(genotyped_cells, BCs, project_name, output_filename, min_reads=min_reads, rare_groups=rare_groups)
        print_all_alleles(genotyped_cells, BCs, project_name, output_alleles_filename)
        if prefix != None:
            run_conversion_frequency(output_filename, prefix, types, guide_range, on_target_site, be_tool)

    distribute_genotype_groups(genotypes, output_figurename)

def run_class_base_editing_combined(sam, bc, project_name, types, cutsite, guide_range, on_target_site, prefix, be_tool=None, min_reads=20, reference=None):

    run_class_base_editing(sam, bc, project_name, types, cutsite, guide_range, on_target_site, \
                           min_reads=min_reads, reference=reference, prefix=prefix, be_tool=be_tool)

if __name__ == "__main__":
    run_class_base_editing(*sys.argv[1:])
