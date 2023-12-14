"""
This script is to calculate contamination rate of single cell sample from HUDEP2.
GFP1 should be linked with BFP1, and GFP2 should be linked with BFP1. 
In untreated (UT) sample, the ratio of GFP/BFP ~ 1.
The contamination rate (background) is defined as (1) GFP2/All*100% in GFP1-BFP1 cell and BFP2/All*100% in GFP1-BFP1 cell 
                                               or (2) GFP1/All*100% in GFP2-BFP2 cell and BFP1/All*100% in GFP2-BFP2 cell 
"""

import sys 
import re
import json

def read_alleles(allele_file):

    alleles_dict = {}
    with open(allele_file, 'r') as f:
        next(f)
        for line in f:
            cell = line.split("\t")[0]
            genotype_group = line.split("\t")[1]
            alleles = line.split("\t")[2].strip()
            if alleles != "NULL":
                alleles_ = alleles.replace("'",'"')
                records = json.loads(alleles_)
            else:
                records = []
            alleles_dict[cell] = {} 
            alleles_dict[cell]["Genotype_group"] = genotype_group
            alleles_dict[cell]["Alleles"] = records

    f.close()

    return alleles_dict

def count_alleles(dictname):

    output_dict = {}
    for key, value in dictname.items():
        output_dict[key] = {}
        output_dict[key]["Genotype_group"] = dictname[key]["Genotype_group"]
        output_dict[key]["Alleles_count"] = {}
        for element in value["Alleles"]:
            count = int(len(element[2]))
            type_ = element[1]
            output_dict[key]["Alleles_count"][type_] = count

    return output_dict

def calculate_contamination_rate(dictname, groups):

    print("Cell_BC\tGenotype_group\tAllele_1_a\tallele_1_a_ratio\tAllele_1_b\tallele_1_b_ratio\tAllele_2_a\tallele_2_a_ratio\tAllele_2_b\tallele_2_b_ratio")
    for key, value in dictname.items():

        if value["Genotype_group"] in ("NULL/NULL","NULL") or re.search("homo", value["Genotype_group"]):
            print("{}\t{}\t{}".format(key,value["Genotype_group"],""))
        else:

            genotype = sorted([value["Genotype_group"].split("/")[0], value["Genotype_group"].split("/")[1]])
            
            if genotype not in groups:
                print("{}\t{}\t{}".format(key,value["Genotype_group"],""))
            else:
                group = groups[1 - groups.index(genotype)]
                allele_1_a = genotype[0]
                allele_1_b = genotype[1]
                allele_2_a = group[0]
                allele_2_b = group[1]
                allele_reads_total = value["Alleles_count"][allele_1_a] + value["Alleles_count"][allele_1_b] + \
                                    value["Alleles_count"][allele_2_a] + value["Alleles_count"][allele_2_b] 
                allele_1_a_ratio = round(value["Alleles_count"][allele_1_a]/allele_reads_total, 4)
                allele_1_b_ratio = round(value["Alleles_count"][allele_1_b]/allele_reads_total, 4)
                allele_2_a_ratio = round(value["Alleles_count"][allele_2_a]/allele_reads_total, 4)
                allele_2_b_ratio = round(value["Alleles_count"][allele_2_b]/allele_reads_total, 4)

                print("{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}".format(key, value["Genotype_group"],
                                                            allele_1_a, allele_1_a_ratio, 
                                                            allele_1_b, allele_1_b_ratio, 
                                                            allele_2_a, allele_2_a_ratio,   
                                                            allele_2_b, allele_2_b_ratio ))


def main():

    # Pre-defined variables -> will change to inputable options
    alleles_groups = [sorted(["GFP1", "BFP1"]), sorted(["GFP2", "BFP2"])]

    alleles_dict = read_alleles(sys.argv[1])

    alleles_count_dict = count_alleles(alleles_dict)

    calculate_contamination_rate(alleles_count_dict, alleles_groups)

if __name__ == "__main__":
    main()