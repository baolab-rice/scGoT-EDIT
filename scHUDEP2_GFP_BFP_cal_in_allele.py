import sys 
import re
import json

selected_types = ("BFP", "GFP1", "GFP2")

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
            alleles_dict[cell] = records

    f.close()

    # print(alleles_dict)
    return alleles_dict

def main():

    alleles2_dict = read_alleles(sys.argv[1])

    # For GFP/BFP calculation
    for key in alleles2_dict.keys():
        GFP = 0
        BFP = 0
        for allele in alleles2_dict[key]:
            if allele[1] == "BFP1" or allele[1] == "BFP2":
                BFP += int(len(allele[2]))
            if allele[1] == "GFP1" or allele[1] == "GFP2":
                GFP += int(len(allele[2]))

        try: 
            ratio = GFP/BFP
        except:
            ratio = ""
        print("{}\tGFP\t{}\tBFP\t{}\t{}".format(key,GFP,BFP,ratio))

if __name__ == "__main__":
    main()