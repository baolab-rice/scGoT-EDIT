## Usage:
## python3 scGoT_edit_denoise.py ALLELES_TXT GENOTYPE_TXT [KNOWN_HOMO_FILE]

import sys
import re
import ast
from math import exp, lgamma, log
import matplotlib.pyplot as plt
from scGoT_edit_categorization import rank_by_group, print_output, genotype_group_stats
from scGoT_edit_base_editing import rank_by_group_BE, print_output_BE, _genotype_stats_from_barcodes
from scGoT_edit_visualization import distribute_genotype_groups

def read_alleles(alleles_file, genotype_file):

    genotypes = {}
    with open(genotype_file,'r') as f:
        header = f.readline().rstrip("\n").split('\t')
        for line in f:
            newline = line.rstrip("\n").split('\t')
            genotypes[newline[0]] = newline[header.index("Genotype")]

    cells = {}
    BCs = []
    with open(alleles_file,'r') as f:
        next(f)
        for line in f:
            newline = line.rstrip("\n").split('\t', 2)
            if len(newline) == 3:
                barcode = re.sub("-1$", "", newline[0])
                BCs.append(barcode)
                if newline[2] != "NULL":
                    alleles = ast.literal_eval(newline[2])
                    for allele in alleles:
                        if allele[0] == "*":
                            allele[0] = len(allele[2])
                    cells[barcode] = {"allele":[allele for allele in alleles if allele[0] != 0],
                                      "allele_raw":alleles,
                                      "genotype_raw":genotypes.get(newline[0]),
                                      "genotype_group_raw":newline[1]}

    return cells, BCs

def pool_background(cells):

    pool_counts = {}
    for sc in cells:
        for allele in cells[sc]["allele"]:
            if allele[1] not in pool_counts:
                pool_counts[allele[1]] = allele[0]
            else:
                pool_counts[allele[1]] += allele[0]

    pool_counts = dict(sorted(pool_counts.items(), key = lambda x: x[1], reverse=True))
    total_counts = sum(pool_counts.values())

    background = {}
    for allele in pool_counts:
        background[allele] = pool_counts[allele] / total_counts

    return background, pool_counts

def find_real_alleles(cells, min_reads):

    top_alleles = {}
    cell_num = 0
    for sc in cells:
        alleles = cells[sc]["allele"]
        if sum([allele[0] for allele in alleles]) >= min_reads:
            top_allele = max(alleles, key = lambda x: x[0])[1]
            if top_allele not in top_alleles:
                top_alleles[top_allele] = 1
            else:
                top_alleles[top_allele] += 1
            cell_num += 1

    real_alleles = []
    for allele in top_alleles:
        if top_alleles[allele] >= max(2, 0.005 * cell_num) and allele not in ["Other", "NULL"]:
            real_alleles.append(allele)

    return real_alleles

def binomial_pvalue(count, total_count, noise_rate):

    if count <= 0:
        return 1.0
    if count > total_count or noise_rate <= 0:
        return 0.0
    if noise_rate >= 1:
        return 1.0

    upper = count > total_count * noise_rate
    i = count if upper else count - 1
    term = exp(lgamma(total_count + 1) - lgamma(i + 1) - lgamma(total_count - i + 1) + i * log(noise_rate) + (total_count - i) * log(1 - noise_rate))
    tail = term
    odds = noise_rate / (1 - noise_rate)
    while term > 0 and (i < total_count if upper else i > 0):
        if upper:
            term *= (total_count - i) / (i + 1) * odds
            i += 1
        else:
            term *= i / (total_count - i + 1) / odds
            i -= 1
        tail += term
        if term < tail * 1e-17:
            break

    if upper:
        return min(1.0, tail)
    return max(0.0, 1.0 - tail)

def estimate_rho(cells, background, real_alleles, min_reads):

    cell_counts = []
    for sc in cells:
        alleles = cells[sc]["allele"]
        total_count = sum([allele[0] for allele in alleles])
        if total_count >= min_reads:
            top_allele = max(alleles, key = lambda x: x[0])[1]
            real_counts = {}
            for allele in alleles:
                if allele[1] in real_alleles:
                    real_counts[allele[1]] = allele[0]
            cell_counts.append([top_allele, total_count, real_counts])

    rho = 0.05
    for i in range(30):
        foreign_reads = 0
        expected_reads = 0
        cell_num = 0
        for top_allele, total_count, real_counts in cell_counts:
            reads = 0
            visible = 0
            for allele in real_alleles:
                count = real_counts.get(allele, 0)
                if allele == top_allele:
                    continue
                if count > 0 and binomial_pvalue(count, total_count, rho * background[allele]) < 0.01:
                    continue
                reads += count
                visible += background[allele]
            if visible > 0:
                foreign_reads += reads
                expected_reads += total_count * visible
                cell_num += 1

        if cell_num < 30:
            return None

        rho_new = min(foreign_reads / expected_reads, 1.0)
        if abs(rho_new - rho) < 0.0005:
            return rho_new
        rho = rho_new

    return rho

def estimate_rho_known_homo(cells, background, real_alleles, known_homo_file, min_reads):

    known = set()
    with open(known_homo_file,'r') as f:
        for line in f:
            known.add(line.strip())

    foreign_reads = 0
    expected_reads = 0
    for sc in cells:
        if sc + "-1" not in known and cells[sc]["genotype_raw"] not in known:
            continue
        alleles = cells[sc]["allele"]
        total_count = sum([allele[0] for allele in alleles])
        top_allele = max(alleles, key = lambda x: x[0])[1]
        visible = sum([background[allele] for allele in real_alleles if allele != top_allele])
        if total_count >= min_reads and visible > 0:
            foreign_reads += sum([allele[0] for allele in alleles if allele[1] in real_alleles and allele[1] != top_allele])
            expected_reads += total_count * visible

    if expected_reads == 0:
        return None

    return min(foreign_reads / expected_reads, 1.0)

def denoise_alleles(cells, background, rho, alpha):

    for sc in cells:
        total_count = sum([allele[0] for allele in cells[sc]["allele"]])

        tested_alleles = []
        cells[sc]["pvalue"] = {}
        for allele in cells[sc]["allele"]:
            noise_rate = rho * background[allele[1]]
            pvalue = binomial_pvalue(allele[0], total_count, noise_rate)
            cells[sc]["pvalue"][allele[1]] = pvalue
            tested_alleles.append([[max(0, round(allele[0] - noise_rate * total_count))] + allele[1:], pvalue])
        tested_alleles.sort(key = lambda x: x[0][0], reverse=True)

        alleles = [tested_alleles[0][0]]
        for allele, pvalue in tested_alleles[1:]:
            if pvalue < alpha:
                alleles.append(allele)
        if len(alleles) < 2:
            if len(alleles[0]) > 3:
                alleles.append([0, "NULL", [], "NA", "NA"])
            else:
                alleles.append([0, "NULL", []])

        cells[sc]["allele"] = alleles
        cells[sc]["allele_denoised"] = [list(allele) for allele in alleles]

    return cells

def filter_low_reads(cells, null_fraction, min_raw_reads=0):

    valid_counts = sorted([cells[sc]["total_valid_count"] for sc in cells])
    trim = int(len(valid_counts) * 0.25)
    valid_counts = valid_counts[trim:len(valid_counts) - trim]
    mid_valid = 0
    if len(valid_counts) > 0:
        mid_valid = sum(valid_counts) / len(valid_counts)
    null_cutoff = null_fraction * mid_valid

    called_cells = {}
    for sc in cells:
        raw_counts = sorted([allele[0] for allele in cells[sc]["allele_raw"]], reverse=True)
        if cells[sc]["total_valid_count"] < null_cutoff or sum(raw_counts[:2]) < min_raw_reads:
            cells[sc]["genotype"] = "NULL/NULL"
            cells[sc]["genotype_group"] = "NULL/NULL"
        if cells[sc]["genotype"] != "NULL/NULL":
            called_cells[sc] = cells[sc]

    return called_cells, mid_valid, null_cutoff

def add_null_counts(cells, barcodes, outputfile):

    with open(outputfile) as f:
        lines = f.read().splitlines()
    header = lines[0].split("\t")
    with open(outputfile, "w") as f:
        f.write(lines[0] + "\n")
        for barcode, line in zip(barcodes, lines[1:]):
            newline = line.split("\t")
            if barcode in cells and cells[barcode]["genotype"] == "NULL/NULL":
                newline[header.index("Total_valid_count")] = str(cells[barcode]["total_valid_count"])
                newline[header.index("Total_count")] = str(cells[barcode]["total_count"])
            f.write("\t".join(newline) + "\n")

def print_denoised_alleles(cells, outputfile):

    f = open(outputfile,'w')

    f.write("Cell_BC\tGenotype_raw\tGenotype_group_raw\tGenotype_group_denoised\tRho_pvals\tRaw_alleles\tDenoised_alleles\n")
    for sc in cells:
        f.write("{}\t{}\t{}\t{}\t{}\t{}\t{}\n".format(sc + "-1", \
                                            cells[sc]["genotype_raw"], cells[sc]["genotype_group_raw"], \
                                            cells[sc]["genotype_group"], cells[sc]["pvalue"], \
                                            cells[sc]["allele_raw"], cells[sc]["allele_denoised"]))
    f.close()

def print_noise(background, pool_counts, notes, outputfile):

    f = open(outputfile,'w')

    for note in notes:
        f.write("# {}\n".format(note))
    f.write("Genotype\tPool_count\tBackground_freq\n")
    for allele in background:
        f.write("{}\t{}\t{:.6f}\n".format(allele, pool_counts[allele], background[allele]))
    f.close()

def plot_background(background, figname):

    genotypes = list(background.keys())[:50]
    freqs = list(background.values())[:50]

    fig, ax = plt.subplots()
    fig.set_size_inches(10.5, 10.5)

    ax.bar(genotypes, freqs)
    plt.xlabel('Genotype', fontweight ='bold', fontsize = 12)
    plt.ylabel('Background frequency', fontweight ='bold', fontsize = 12)
    plt.title('Pool-wide background distribution (top 50)', fontweight ='bold', fontsize = 12)
    plt.xticks(rotation=90, fontsize = 8)

    plt.savefig(figname, dpi=300, bbox_inches='tight')
    plt.close(fig)

def run_denoise_class(alleles_file, genotype_file, known_homo_file=None, min_reads=20, alpha=0.05, null_fraction=0.02):

    cells, BCs = read_alleles(alleles_file, genotype_file)

    background, pool_counts = pool_background(cells)
    real_alleles = find_real_alleles(cells, min_reads)
    if known_homo_file != None:
        rho = estimate_rho_known_homo(cells, background, real_alleles, known_homo_file, min_reads)
    else:
        rho = estimate_rho(cells, background, real_alleles, min_reads)

    if rho == None:
        rho = 0.0
        notes = ["Note: contamination rate (rho) not identifiable; alleles are not corrected."]
    else:
        notes = ["Contamination rate (rho): {:.4f}".format(rho)]

    denoised_cells = denoise_alleles(cells, background, rho, alpha)

    base_editing = alleles_file.endswith(("_BE_alleles.txt", "_BEcom_alleles.txt"))
    if base_editing:
        genotyped_cells = rank_by_group_BE(denoised_cells, min_reads=1)
        called_cells, mid_valid, null_cutoff = filter_low_reads(genotyped_cells, null_fraction, min_reads)
    else:
        genotyped_cells = rank_by_group(denoised_cells)
        called_cells, mid_valid, null_cutoff = filter_low_reads(genotyped_cells, null_fraction)
    notes.append("50MidValid: {:.2f}; NULL/NULL if Total_valid_count < {:.2f}".format(mid_valid, null_cutoff))

    for note in notes:
        print("[scGoT-edit Genotyping][{}]".format(note))

    prefix = alleles_file.replace("_alleles.txt", "")
    output_filename = prefix + "_genotype_denoised.txt"
    output_alleles_filename = prefix + "_alleles_denoised.txt"
    output_noise_filename = prefix + "_noise.txt"
    output_figurename = prefix + "_genotype_distribution_denoised.png"
    output_background_figurename = prefix + "_alleles_denoised_background.png"

    if base_editing:
        genotypes, rare_groups = _genotype_stats_from_barcodes(called_cells, BCs, min_reads=1)
        print_output_BE(called_cells, BCs, "", output_filename, min_reads=1, rare_groups=rare_groups)
    else:
        genotypes = genotype_group_stats(genotyped_cells)
        print_output(called_cells, BCs, "", output_filename)
    add_null_counts(genotyped_cells, BCs, output_filename)
    print_denoised_alleles(genotyped_cells, output_alleles_filename)
    print_noise(background, pool_counts, notes, output_noise_filename)

    plot_background(background, output_background_figurename)
    distribute_genotype_groups(genotypes, output_figurename)

if __name__ == "__main__":
    run_denoise_class(*sys.argv[1:])
