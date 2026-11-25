import sys 

def read_file(filename):

    if filename != None:


        with open(filename,'r') as f:
            next(f)
            for line in f:
                alleles = []
                line = line.strip()
                newline = line.split("\t")
                if newline[3] == "-8":
                    alleles.append("-8")
                if newline[1] == "-1":
                    alleles.append("-1")
                if newline[2] == "-3":
                    alleles.append("-3")
                if newline[4] == "-12":
                    alleles.append("-12")
                if len(alleles) == 0:
                    allele = "NULL"
                elif len(alleles) > 1:
                    allele = alleles[0] + "/" + alleles[1]
                else:
                    allele = alleles[0]   
                print("{}\t{}".format(newline[0],"Genotype:" +allele))

        f.close()

def main():
    read_file(sys.argv[1])

if __name__ == "__main__":
    main()
