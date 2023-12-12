import sys 
import re

# file1 = counts, file2 = ratios

def main():

    counts = {}
    with open(sys.argv[1], 'r') as f:
        next(f)
        for line in f:
            line_split = line.strip().split("\t")
            counts[line_split[0][:16]] = line_split
    f.close()

    ratios = {} 
    with open(sys.argv[2], 'r') as f:
        next(f)
        for line in f:
            line_split = line.strip().split("\t")
            # for both GFP and BFP
            # ratios[line_split[0][:16]] = line_split[14]
            # for neither or undetermined 
            ratios[line_split[0][:16]] = 0
    f.close()

    for bc in ratios.keys():
        if bc in counts:
            counts[bc].append(ratios[bc])
    
    print("cell_ID\tsample\ttotal_RNA_count\tchrEGFP-gene\tHBB\
          \tEGFP+HBB\tNormailized_EGFP\tNormalized_EGFP+HBB\tNormalized2_EGFP\
          \tNormalized2_EGFP+HBB\tGenotype_group\tGFP\tBFP\tGFP+BFP\tratio\
          \tNormalized2_GFP_EGFP\tNormalized2_BFP_EGFP\tNormalized2_GFP_EGFP\tNormalized2_BFP_EGFP\tGFP_BFP_ratio")
    for bc, value in counts.items():
        for element in value:
            print(element, end="\t")
        print("\n")


if __name__ == "__main__":
    main()