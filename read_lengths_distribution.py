from Bio import SeqIO
import sys 
import matplotlib.pyplot as plt


def main():

    records = SeqIO.parse(sys.argv[1], "fastq")

    read_length = []

    for record in records:
        read_length.append(len(record.seq))

    plt.hist(read_length)
    plt.xlabel('Read length')
    plt.ylabel('Count')
    # plt.yscale('log')
    plt.show() 


if __name__ == '__main__':
    main()