import sys 
import re

def main():

    with open(sys.argv[1], 'r') as f:
        next(f)
        for line in f:
            line_split = line.split('\t')
            allele1 = line_split[4]
            count1 = int(line_split[5])
            allele2 = line_split[9]
            count2 = int(line_split[10])

            if allele1 == "GFP1" or allele1 == "GFP2":
                print(round(count1/count2, 6))
            else:
                print(round(count2/count1, 6))

if __name__ == "__main__":
    main()