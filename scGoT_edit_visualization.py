import os
import numpy as np
import sys
import matplotlib.pyplot as plt
from matplotlib.ticker import FixedLocator, FormatStrFormatter, MultipleLocator, NullLocator

def distribute_genotype_groups(data_dict, figname):

    data_list = sorted(data_dict.items(), key = lambda x: x[1], reverse=True)
    # 
    #data_list = [x for x in data_list if x[0] != "NULL/NULL"]

    genotypes = [x[0] for x in data_list]
    counts = [int(x[1]) for x in data_list]
    total_counts = sum(counts)

    fig, ax = plt.subplots()
    fig.set_size_inches(10.5, 10.5)

    bars = ax.bar(genotypes, counts)
    plt.xlabel('Genotype group', fontweight ='bold', fontsize = 12)
    plt.ylabel('Cell counts', fontweight ='bold', fontsize = 12)
    plt.xticks(rotation=45, ha='right')

    # Add value to bar
    ax.bar_label(bars)

    plt.savefig(figname, dpi=300)

    genotypes_counts = figname.replace(".png",".txt")
    f = open(genotypes_counts,"w")
    for i in range(len(genotypes)):
        f.write("{}\t{}\t{}\n".format(genotypes[i],counts[i],round(counts[i]/total_counts, 4)))

def read_total_valid_counts(genotype_file):

    counts = []
    with open(genotype_file,'r') as f:
        valid_index = next(f).rstrip("\n").split('\t').index("Total_valid_count")
        for line in f:
            try:
                counts.append(float(line.rstrip("\n").split('\t')[valid_index]))
            except (IndexError, ValueError):
                continue
    counts = np.array(counts)

    return counts[np.isfinite(counts)]

def plot_fraction_histogram(sample_name, counts, figname):

    pseudo = 1
    log_start = -3
    log_end = 1
    bin_w = 0.1
    y_tick = 50

    counts = np.asarray(counts, dtype=float)
    n = len(counts)
    if n == 0:
        print("[scHBB Genotyping][Note: no Total_valid_count for {}; fraction plot skipped.]".format(sample_name))
        return

    q1, q3 = np.percentile(counts, [25, 75])
    middle = counts[(counts >= q1) & (counts <= q3)]
    iq_mean = middle.mean()
    denom = iq_mean + pseudo
    fraction = (counts + pseudo) / denom

    n_bins = int(round((log_end - log_start) / bin_w))
    lo = np.round(log_start + bin_w * np.arange(n_bins), 6)
    hi = np.round(lo + bin_w, 6)
    x = 10 ** np.round(lo + bin_w / 2, 2)
    y = np.array([np.sum((fraction >= 10 ** l) & (fraction < 10 ** h)) for l, h in zip(lo, hi)])
    labels = ["{:.3f}-{:.3f}".format(10 ** l, 10 ** h) for l, h in zip(lo, hi)]

    n_zeros = int(np.sum(counts == 0))
    n_unbinned = n - int(y.sum())
    n_below = int(np.sum(fraction < 10 ** lo[0]))
    n_above = int(np.sum(fraction >= 10 ** hi[-1]))
    zero_bin = (10 ** lo <= pseudo / denom) & (pseudo / denom < 10 ** hi)
    report = ["{} cells, {} with Total_valid_count = 0".format(n, n_zeros),
              "Q1 = {:g}, Q3 = {:g}; IQ mean = {:.4f} over {} cells with Q1 <= count <= Q3; "
              "denominator (IQ mean + {:g}) = {:.4f}".format(q1, q3, iq_mean, len(middle), pseudo, denom)]
    if n_unbinned:
        report.append("Warning: {} cells are in no bin ({} below {:g}, {} at or above {:g})".format(
            n_unbinned, n_below, 10 ** lo[0], n_above, 10 ** hi[-1]))
    if n_zeros and zero_bin.any() and y[zero_bin][0] != n_zeros:
        report.append("Warning: the bin of the zero-count cells holds {} cells, not {}".format(y[zero_bin][0], n_zeros))

    fig, ax = plt.subplots()
    fig.set_size_inches(16, 5.75)

    ax.plot(x, y, color="#2E5F7F", linewidth=1.5, marker="o", markersize=8, clip_on=False, zorder=3)

    ax.set_xscale("log")
    ax.set_xlim(10 ** lo[0], 10 ** hi[-1])
    ax.xaxis.set_major_locator(FixedLocator(10.0 ** np.arange(np.ceil(log_start), np.floor(log_end) + 1)))
    ax.xaxis.set_major_formatter(FormatStrFormatter("%.3f"))
    ax.xaxis.set_minor_locator(NullLocator())

    top = max(y.max(), 1) * 1.05
    steps = [y_tick * m * 10 ** k for k in range(6) for m in (1, 2, 5)]
    step = next((s for s in steps if top <= 10 * s), steps[-1])
    ax.set_ylim(0, step * np.ceil(top / step))
    ax.yaxis.set_major_locator(MultipleLocator(step))

    ax.grid(True, color="#D9D9D9", linewidth=0.8)
    ax.set_axisbelow(True)
    for side, spine in ax.spines.items():
        spine.set_color("#BFBFBF" if side in ("left", "bottom") else "#D9D9D9")
    ax.tick_params(length=0, pad=8, colors="#595959", labelsize=11)

    description = "Fraction distribution with +{:g} pseudocount (log10 x-axis)".format(pseudo)
    separator = ":\n" if len(sample_name + ": " + description) > 80 else ": "
    plt.title(sample_name + separator + description, color="#595959", fontsize=15, pad=12)
    plt.xlabel("Fraction = (Total_valid_count + {0:g}) / IQ mean of (count + {0:g})   (log10 scale)".format(pseudo),
               color="#595959", fontsize=12)
    plt.ylabel("Number of cells", color="#595959", fontsize=12)

    plt.savefig(figname, dpi=300, bbox_inches="tight")
    plt.close(fig)

    with open(os.path.splitext(figname)[0] + ".txt", "w") as f:
        for line in report:
            f.write("# " + line + "\n")
        f.write("Bin\tFraction\tCells\n")
        for i in range(n_bins):
            f.write("{}\t{:g}\t{}\n".format(labels[i], x[i], y[i]))

    return figname

def plot_fraction_before_after(genotype_file, denoised_file):

    if genotype_file.endswith("_genotype.txt"):
        prefix = genotype_file[:-len("_genotype.txt")]
    else:
        prefix = os.path.splitext(genotype_file)[0]
    sample_name = os.path.basename(prefix)

    figures = []
    for path, stage, suffix in ((genotype_file, "before", ""), (denoised_file, "after", "_denoised")):
        figname = plot_fraction_histogram("{} ({} denoising)".format(sample_name, stage), read_total_valid_counts(path),
                                          prefix + "_fraction_distribution" + suffix + ".png")
        if figname:
            figures.append(figname)
    return figures
