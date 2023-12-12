from Bio import SeqIO
import random
import sys


def main():

    record_dict = SeqIO.to_dict(SeqIO.parse(sys.argv[1], "fastq"))

    dict_size = int(len(record_dict)/2)

    print(dict_size)

    random_reads = random.sample(record_dict.items(), dict_size)

    remain_reads = {k:v for k,v in record_dict.items() if k not in random_reads}

    print(filename1,filename2)

    filename1 = "".join(sys.argv[1].split('.')[:-1]) + "_subset1.fastq"
    filename2 = "".join(sys.argv[1].split('.')[:-1]) + "_subset2.fastq"

    f1 = open(filename1,'w')
    for readID, sequence in random_reads:
        f1.write(">{}\n".format(readID.split("_")[0]))
        f1.write("{}\n".format(sequence.seq))
    f1.close()

    f2 = open(filename2,'w')
    for readID, sequence in remain_reads:
        f2.write(">{}\n".format(readID.split("_")[0]))
        f2.write("{}\n".format(sequence.seq))
    f2.close()

if __name__ == '__main__':
    main()