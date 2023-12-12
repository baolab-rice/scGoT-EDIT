import sys 
import re
import json

## Usage: python3 scHUDEP2_nested_genotyping <output_alleles1> <output_alleles2>
## allele2 will be mapped to allele1 by linking shared UMIs

selected_types = ("BFP1", "BFP2", "GFP1", "GFP2")

def read_alleles(allele_file):

    alleles_dict = {}
    with open(allele_file, 'r') as f:
        next(f)
        for line in f:
            cell = line.split("\t")[0]
            alleles = line.split("\t")[1].strip()
            if alleles != "NULL":
                alleles_ = alleles.replace("'",'"')
                records = json.loads(alleles_)
            else:
                records = []
            alleles_dict[cell] = records

    f.close()

    # print(alleles_dict)
    return alleles_dict

def UMI_to_genotype(dict1, dict2):

    # Since cells are shared between alleles1 and alleles2, we loop each cell to do the mapping
    for cell in dict1.keys():

        alleles1 = dict1[cell]
        alleles2 = dict2[cell]

        if alleles1 != [] and alleles2 != []:
            for i in range(len(alleles1)):
                allele1 = alleles1[i]

                allele_to_remove = []
                if allele1[0] != 0 and allele1[0] != "0":
                    types = ["NULL"]
                    for j in range(len(allele1[2])):
                        flag_mod = False
                        UMI = allele1[2][j]
                        for allele2 in alleles2:
                            if UMI in allele2[2]:
                                dict1[cell][i][2][j] = allele2[1]
                                if allele2[1] not in types:
                                    # record genotypes appeared
                                    types.append(allele2[1])
                                # if not modified, UMI -> NULL
                                flag_mod = True
                        if flag_mod == False:
                            dict1[cell][i][2][j] = "NULL"

                    # count and map the genotypes 
                    mapped_types = []
                    for type_ in types:
                        num = dict1[cell][i][2].count(type_)
                        if type_ == "GFP1" or type_ == "GFP2":
                            genotype = "GFP"
                            mapped_types.append((num, genotype))
                        elif type_ == "BFP1" or type_ == "BFP2":
                            genotype = "BFP"
                            BFP_type = (num, genotype)
                        elif type_ == "NULL":
                            genotype = "NULL"
                            NULL_type = (0, genotype)
                            # NULL_type = (num, genotype)
                        else:
                            genotype = "Other"
                            mapped_types.append((num, genotype))

                    # merge same genotype
                    GFP_list = []
                    Other_list = []
                    types_to_remove = []
                    for mapped_type in mapped_types:
                        if mapped_type[1] == "GFP":
                            GFP_list.append(mapped_type[0])
                            types_to_remove.append(mapped_type)
                        if mapped_type[1] == "Other":
                            Other_list.append(mapped_type[0])
                            types_to_remove.append(mapped_type)
                    for type_ in types_to_remove:
                        mapped_types.remove(type_)
                    mapped_types.append((sum(GFP_list),"GFP"))
                    mapped_types.append(BFP_type)
                    mapped_types.append((sum(Other_list),"Other"))
                    mapped_types.append(NULL_type)

                    dict1[cell][i][2] = mapped_types
                else:
                    allele_to_remove.append(allele1)

            # an unexplained bug
            allele_to_remove = [[0, "HDR", []],[0, "HBD", []], [0, "SCD", []]]
            for allele in allele_to_remove:
                try:
                    dict1[cell].remove(allele)
                except:continue

    
    return dict1 

def output_top_two(dictname):

    print("Cell_BC\tAllele_1\tCount_1\tSubtype_1_1\tSubcount_1_1\tSubtype_1_2\tSubcount_1_2\tSubtype_1_3\tSubcount_1_3\tSubtype_1_4\tSubcount_1_4\t\
                    Allele_2\tCount_2\tSubtype_2_1\tSubcount_2_1\tSubtype_2_2\tSubcount_2_2\tSubtype_2_3\tSubcount_2_3\tSubtype_2_4\tSubcount_2_4")
    for key, value in dictname.items():
        if value != []:
            
            if len(value) == 1:
                print("{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}".format(key,value[0][1],value[0][0],
                                                                          value[0][2][0][1],value[0][2][0][0],
                                                                          value[0][2][1][1],value[0][2][1][0],
                                                                          value[0][2][2][1],value[0][2][2][0],
                                                                          value[0][2][3][1],value[0][2][3][0])
                      )
            if len(value) > 1:
                print("{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}".format(key,value[0][1],value[0][0],
                                                                          value[0][2][0][1],value[0][2][0][0],
                                                                          value[0][2][1][1],value[0][2][1][0],
                                                                          value[0][2][2][1],value[0][2][2][0],
                                                                          value[0][2][3][1],value[0][2][3][0],
                                                                          value[1][1],value[1][0],
                                                                          value[1][2][0][1],value[1][2][0][0],
                                                                          value[1][2][1][1],value[1][2][1][0],
                                                                          value[1][2][2][1],value[1][2][2][0],
                                                                          value[1][2][3][1],value[1][2][3][0])
                      )                
        else:
            print(key)

def output_determined(dictname):

    print("Cell_BC\tAllele_1\tCount_1\tDistribution_1\tSubtype_1\tSubcount_1\tAllele_2\tCount_2\tDistribution_2\tSubtype_2\tSubcount_2\tGenotype_group\tboth_GFP_BFP\tGFP_BFP_ratio")

    for key, value in dictname.items():
        if value != []:
            if value[0][0] == "*":
                genotype_group = "homo_" + re.split(r'[\+\-]',value[0][1])[0]
                if "+" in value[0][1]:
                    distribution_1 = int(re.split(r'[\+\-]',value[0][1])[1])
                elif "-" in value[0][1]:
                    distribution_1 = -1 * int(re.split(r'[\+\-]',value[0][1])[1])
                else:
                    distribution_1 = "NULL"

                subtype_1 = value[0][2][0][1]
                subcount_1 = value[0][2][0][0] 
                subtype_2 = value[0][2][1][1]
                subcount_2 = value[0][2][1][0] 

                # If other types more than the GFP or BFP
                ##! This definition needs more care 
                if subtype_2 not in ("GFP", "BFP"):
                    if subtype_1 == "GFP":
                        ratio = 100
                    elif subtype_1 == "BFP":
                        ratio = 0     
                elif subtype_1 == "GFP":
                    ratio = subcount_1/subcount_2
                else:
                    ratio = subcount_2/subcount_1

                both_flag = "homo"

                print("{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}".format(key,value[0][1],value[0][0],distribution_1,
                                                                        subtype_1,subcount_1,
                                                                        value[0][1],value[0][0],distribution_1,
                                                                        subtype_2,subcount_2,
                                                                        genotype_group,both_flag,ratio) 
                )  
                 
            else:
                genotypes = [re.split(r'[\+\-]',value[0][1])[0],re.split(r'[\+\-]',value[1][1])[0]]
                genotype_group = sorted(genotypes)[0] + "/" + sorted(genotypes)[1]

                if "+" in value[0][1]:
                    distribution_1 = int(re.split(r'[\+\-]',value[0][1])[1])
                elif "-" in value[0][1]:
                    distribution_1 = -1 * int(re.split(r'[\+\-]',value[0][1])[1])
                else:
                    distribution_1 = "NULL"

                if "+" in value[1][1]:
                    distribution_2 = int(re.split(r'[\+\-]',value[1][1])[1])
                elif "-" in value[1][1]:
                    distribution_2 = -1 * int(re.split(r'[\+\-]',value[1][1])[1])
                else:
                    distribution_2 = "NULL"
                # 4-fold filter
                if value[0][2][0][0] > 4*value[0][2][1][0]:
                    subtype_1 = value[0][2][0][1]
                    subcount_1 = value[0][2][0][0]
                else:
                    subtype_1 = "Undetermined"
                    subcount_1 = "NULL"
                if value[1][2][0][0] > 4*value[1][2][1][0]:
                    subtype_2 = value[1][2][0][1]
                    subcount_2 = value[1][2][0][0]
                else:
                    subtype_2 = "Undetermined"
                    subcount_2 = "NULL"

                grouped_subtypes = (subtype_1, subtype_2)
                sorted(grouped_subtypes)
                grouped_types = ("GFP", "BFP")
                sorted(grouped_types)
            
                if sorted(grouped_subtypes) == sorted(grouped_types):
                    both_flag = "Yes"
                else:
                    both_flag = "No"

                print("{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t".format(key,value[0][1],value[0][0],distribution_1,
                                                                        subtype_1,subcount_1,
                                                                        value[1][1],value[1][0],distribution_2,
                                                                        subtype_2,subcount_2,
                                                                        genotype_group,both_flag,"Non_homo") 
                )  

def main():

    alleles1_dict = read_alleles(sys.argv[1])
    alleles2_dict = read_alleles(sys.argv[2])

    allele1_mapped_dict1 = UMI_to_genotype(alleles1_dict, alleles2_dict)

    # Ranked by count
    for cell in allele1_mapped_dict1.keys():
        for i in range(len(allele1_mapped_dict1[cell])):
            allele1_mapped_dict1[cell][i][2] = sorted(allele1_mapped_dict1[cell][i][2],reverse=True)

    # output_top_two(allele1_mapped_dict1)

    output_determined(allele1_mapped_dict1)



if __name__ == "__main__":
    main()