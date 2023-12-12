import sys 

# Apply to genotyped results w/GFP/BFP in scHUDEP2

def main():

    with open(sys.argv[1], 'r') as f:
        next(f)
        print("Cell\tratio\tsample")
        for line in f:
            line_split = line.split("\t")
            cell = line_split[0]
            allele1 = line_split[1]
            if line_split[2] == "*":
                allele1_reads = 1
            else:
                allele1_reads = int(line_split[2])
            allele2 = line_split[4]
            if line_split[5] == "*":
                allele2_reads = 1
            else:
                allele2_reads = int(line_split[5])


            if allele1 == "GFP1" or allele1 == "GFP2" and allele2 == "BFP":
                print("{}\t{}\tRNP".format(cell,allele1_reads/allele2_reads))
            elif allele2 == "GFP1" or allele2 == "GFP2" and allele1 == "BFP":
                print("{}\t{}\tRNP".format(cell,allele2_reads/allele1_reads))
            elif "GFP" in allele1 and "GFP" in allele2:
                print("{}\t{}\tRNP".format(cell,10))
            elif "BFP" in allele1 and "BFP" in allele2:
                print("{}\t{}\tRNP".format(cell,0))
                    
        f.close()

if __name__ == '__main__':
    main()