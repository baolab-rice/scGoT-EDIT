import sys
import re
from scHUDEP2_GFP_BFP_background import read_alleles, count_alleles

"""
This script is designed for counting every allele genotype detected in each cell. To note that the reads used here have been consolidated.
"""

def main():

    alleles_dict = read_alleles(sys.argv[1])

    alleles_count_dict = count_alleles(alleles_dict)

    genotype_group = {}

    for cell in alleles_count_dict:

        print(cell, end='\t') 
        print(alleles_count_dict[cell]["Genotype_group"], end='\t')

        i = 0
        total_count = 0
        type_and_count = []
        for type in alleles_count_dict[cell]["Alleles_count"].keys():
            count = alleles_count_dict[cell]["Alleles_count"][type]
            total_count += count 

            if int(count) != 0:

                type_and_count.append((type, count))

                type_group = re.split(r'[\+\-]', type)[0]

                if type_group not in genotype_group:
                    genotype_group[type_group] = count
                else:
                    genotype_group[type_group] += count

            # Allele limitation control
            # i += 1
            # if i > 2:
                # break
        
        print(total_count, end='\t')

        for element in type_and_count:
            print(element[0], end='\t')
            print(element[1], end='\t')
        
        print(end='\n')

    reads = 0
    for genotype in genotype_group:
        reads += genotype_group[genotype]
    
    print("{}\t{}\t{}".format("SCD",genotype_group["SCD"], round(genotype_group["SCD"]/reads*100,2)))
    print("{}\t{}\t{}".format("HBD",genotype_group["HBD"], round(genotype_group["HBD"]/reads*100,2)))
    print("{}\t{}\t{}".format("HDR",genotype_group["HDR"], round(genotype_group["HDR"]/reads*100,2)))
    print("{}\t{}\t{}".format("SI_In",genotype_group["SI_In"], round(genotype_group["SI_In"]/reads*100,2)))
    print("{}\t{}\t{}".format("SI_Out",genotype_group["SI_Out"], round(genotype_group["SI_Out"]/reads*100,2)))
    print("{}\t{}\t{}".format("LD",genotype_group["LD"], round(genotype_group["LD"]/reads*100,2)))
    print("{}\t{}\t{}".format("LI",genotype_group["LI"], round(genotype_group["LI"]/reads*100,2)))

    print(round(genotype_group["SCD"]/reads*100,2), 
          round(genotype_group["HBD"]/reads*100,2), 
          round(genotype_group["HDR"]/reads*100,2), 
          round(genotype_group["SI_In"]/reads*100,2),
          round(genotype_group["SI_Out"]/reads*100,2),
          round(genotype_group["LD"]/reads*100,2),
          round(genotype_group["LI"]/reads*100,2))



if __name__ == "__main__":
    main()
