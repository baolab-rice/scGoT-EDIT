import sys
import re

ref = "CAAGCAGAAGACGGCATACGAGATCGGGACGGGTGACTGGAGTTCAGACGTGTGCTCTTCCGATCTACTGTGTTCACTAG\
CAACCTCAAACAGACACCATGGTGCACCTGACTCCTGTGGAGAAGTCTGCCGTTACTGCCCTGTGGGGCAAGGTGAACGT\
GGATGAAGTTGGTGGTGAGGCCCTGGGCAGGCTGCTGGTGGTCTACCCTTGGACCCAGAGGTTCTTTGAGTCCTTTGGGG\
ATCTGTCCACTCCTGATGCTGTTATGGGCAACCCTAAGGTGAAGGCTCATGGCAAGAAAGTGCTCGGTGCCTTTAGTGAT\
GGCCTGGCTCACCTGGACAACCTCAAGGGCACCTTTGCCACACTGAGTGAGCTGCACTGTGACAAGCTGCACGTGGATCC\
TGAGAACTTCAGGCTCCTGGGCAACGTGCTGGTCTGTGTGCTGGCCCATCACTTTGGCAAAGAATTCACCCCACCAGTGC\
AGGCTGCCTATCAGAAAGTGGTGGCTGGTGTGGCTAATGCCCTGGCCCACAAGTATCACTAAGCTCGCTTTCTTGCTGTC\
CAATTTCTATTAAAGGTTCCTTTGTTCCCTAAGTCCAACTACTAAACTGGGGGATATTATGAAGGGCCTTGAGCATCTGG\
ATTCTGCCTAATAAAAAACATTTATTTTCATTGCAAAAAAAAAAAAAAAAAAAAAAAAAAAAANNNNNNNNNNNNNNNNN\
NNNNNNNNNAGATCGGAAGAGCGTCGTGTAGGGAAAGAGTGTACGAATTCGTGTAGATCTCGGTGGTCGCCGTATCATT"

stop_codon = ["TAA","TAG","TGA"]

def read_file(filename):

    genotypes = {"ori":ref[98:536]}

    with open(filename, 'r') as f:
        next(f)
        for line in f:
            line_split = line.split(',')
            genotype = line_split[9]
            if "SI" in genotype:
                if "homo" in genotype:
                    name = genotype[5:]
                    if name not in genotypes:
                        pos = genotype.split("_")[3]
                        poses = pos.split(":")
                        if "+" not in genotype:
                            seq = ref[98:int(poses[0])-1] + ref[int(poses[1])-1:536]
                            genotypes[name] = seq
                        else:
                            seq = ref[98:int(poses[0])-1] + "N"*(int(poses[1])-int(poses[0])) + ref[int(poses[0])-1:536]
                            genotypes[name] = seq

                else:
                    genotype_ = genotype.split("/")
                    if "SI" in genotype_[0]:
                        name = genotype_[0]
                        if name not in genotypes:
                            pos = genotype_[0].split("_")[2]
                            poses = pos.split(":")
                            if "+" not in genotype_[0]:
                                seq = ref[98:int(poses[0])-1] + ref[int(poses[1])-1:536]
                                genotypes[name] = seq
                            else:
                                seq = ref[98:int(poses[0])-1] + "N"*(int(poses[1])-int(poses[0])) + ref[int(poses[0])-1:536]
                                genotypes[name] = seq
                    elif "SI" in genotype[1]:
                        name = genotype_[1]
                        if name not in genotypes:
                            pos = genotype_[1].split("_")[2] 
                            poses = pos.split(":")
                            if "+" not in genotype_[1]:
                                seq = ref[98:int(poses[0])-1] + ref[int(poses[1])-1:536]
                                genotypes[name] = seq
                            else:
                                seq = ref[98:int(poses[0])-1] + "N"*(int(poses[1])-int(poses[0])) + ref[int(poses[0])-1:536]
                                genotypes[name] = seq

    return genotypes




 #   pass


def main():
    genotypes = read_file(sys.argv[1])
    print("Genotype\tCodon\tExon\tPTC\tRef_start\tRef_end\tSeq\tSeq_before_PTC")
    for genotype in genotypes:
        seq = genotypes[genotype]
        seq_ = seq
        i = 0
        
        while i < len(seq_):
            Seq_ = seq_[i:i+3]
            if Seq_ in stop_codon:
                if i+99 < 190:
                    exon = 1
                elif i+99 < 413:
                    exon = 2
                else:
                    exon = 3 # NS10
                codon_pos = int(i/3) + 1
                print("{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}".format(genotype, Seq_, exon, codon_pos,i+99, i+2+99, seq, ref[0:i+102]))
                break
            i += 3

if __name__ == '__main__':
    main()

