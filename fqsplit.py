from Bio import SeqIO
import random
import sys


def main():

    record_dict1 = SeqIO.to_dict(SeqIO.parse(sys.argv[1], "fastq"))
    record_dict2 = SeqIO.to_dict(SeqIO.parse(sys.argv[2], "fastq"))

    print("A")

    remain_reads = {k:v for k,v in record_dict1.items() if k not in record_dict2}

    print("B")

    filename2 = "".join(sys.argv[1].split('.')[:-1]) + "_subset2.fastq"

    f2 = open(filename2,'w')
    for readID, sequence in remain_reads:
        f2.write(">{}\n".format(readID.split("_")[0]))
        f2.write("{}\n".format(sequence.seq))
    f2.close()

if __name__ == '__main__':
    main()