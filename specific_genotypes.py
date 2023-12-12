import sys
import re


mutOfinterest = ["-3", "-12"]
newlines = []
with open(sys.argv[1], "r") as f:
    next(f)
    for line in f:
        genotype = line.strip()
        if genotype != "NULL/NULL" and genotype != "multi":
            if "homo" in genotype:
                res = re.search('-', genotype)
                if res != None:
                    allele = genotype[res.start():len(genotype)]
                    # print(allele)
                    for mut in mutOfinterest:
                        if mut == allele:
                            status = mut
                            break
                        else:
                            status = "FALSE"
                else: status = "FALSE"
            else:
                alleles = genotype.split("/")
                res = re.search('-', alleles[0])
                if res != None:
                    allele = alleles[0][res.start():len(alleles[0])]
                    for mut in mutOfinterest:
                        if mut == allele:
                            status1 = mut
                            # print(genotype, allele, status1)
                            break
                        else:
                            status1 = "FALSE"
                else: status1 = "FALSE"
                res = re.search('-', alleles[1])
                if res != None:
                    allele = alleles[1][res.start():len(alleles[1])]
                    for mut in mutOfinterest:
                        if mut == allele:
                            status2 = mut
                            # print(genotype, allele, status2)
                            break
                        else:
                            status2 = "FALSE" 
                else: status2 = "FALSE"


                if status1 == "FALSE":
                    if status2 == "FALSE":
                        status = "FALSE"
                    else:
                        status = status2
                else:
                    if status2 == "FALSE":
                        status = status1
                    else:
                        status = status1 + "/" + status2
            
        else: status = "FALSE"
        newlines.append([genotype, status])
    f.close()

for element in newlines:
    print("{}\t{}".format(element[0], element[1]))
