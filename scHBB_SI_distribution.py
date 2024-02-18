import sys
import re
import argparse
import pandas as pd
from scHUDEP2_GFP_BFP_background import read_alleles, count_alleles


def quantify_alleles(filename):
    
    alleles_dict = read_alleles(filename)
    alleles_count_dict = count_alleles(alleles_dict)

    SIs = {}
    i = -50
    while i < 51:
        SIs[str(i)] = 0
        i += 1
   

    for cell in alleles_count_dict:

        for type in alleles_count_dict[cell]["Alleles_count"].keys():
            if re.search("SI", type):
                count = alleles_count_dict[cell]["Alleles_count"][type]

                type_ = type.split('_')[1]
                size = re.split(r'[\+\-]', type_)[1]
                if "+" in type_:
                    SI = str(size)
                elif "-" in type_:
                    SI = "-" + str(size)
                SIs[SI] += count
        
    return SIs


def main():

    input_file = sys.argv[1]
    SIs = quantify_alleles(input_file)

    output_file = sys.argv[1].replace(".txt", "_SIs.txt")
    f = open(output_file, 'w')
    for SI in SIs:
        f.write("{}\t{}\n".format(SI, SIs[SI]))



if __name__ == "__main__":

    desc = "This script is for quantification of small INDELs from the _genotype outcome (cell level) or _allleles outcome (mRNA/transcript level)."

    # parser = argparse.ArgumentParser(description=desc)

    # parser.add_argument('-g','--genotype',help="Small INDELs quantification in cell level.")
    # parser.add_argument('-a','--alleles',help="Small INDELs quantification in mRNA/transcript level.")

    # args = parser.parse_args()

    main()
