import numpy as np
import sys
import matplotlib.pyplot as plt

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
