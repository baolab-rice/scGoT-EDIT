from Bio import SeqIO
import sys


def main():
    file1_dict = SeqIO.to_dict(SeqIO.parse(sys.argv[1], "fasta"))
    file2_dict = SeqIO.to_dict(SeqIO.parse(sys.argv[2], "fasta"))
    
    UMI_list = []
    for key, value in file1_dict.items():
        UMI_list.append(value)

    print(UMI_list)


if __name__ == '__main__':
    main()