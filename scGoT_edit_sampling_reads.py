from Bio import SeqIO
from scGoT_edit_pipeline import sampling_test
from subprocess import Popen, PIPE
from itertools import count
import random
import sys

def main():
    c = count()
    record_dict = SeqIO.to_dict(SeqIO.parse(sys.argv[1], "fasta"),
                    key_function = lambda x: f"{x.id}_seqNum{next(c)}")

    types = "SCD_CCTGTGGAG,HBD_CCTGAGGAG,HDR_CCTGAAGAG"
    cutsite = "137"
    reference = "/Users/mingmingcao/Desktop/scRNAseq/scHBB/data/reference/HBB_sc_cDNA_final_cell_bc_202301.fa"
    barcodes = "/Users/mingmingcao/Desktop/scRNAseq/scHBB/scHBB/7_samples_transcriptome/BCs/scHBB_RNP3_BCs.csv"

    seeds = [0,1,2,3,4]
    groups = [500000, 1000000, 2000000, 3000000, 4000000]

    for seed in seeds:
        random.seed(seed)

        for i in range(len(groups)):
            random_reads = random.sample(record_dict.items(), groups[i])
            filename = sys.argv[1].replace(".fasta","") + "_" + str(groups[i]) + "_" + str(seed) + ".fasta"

            f = open(filename,'w')
            for readID, sequence in random_reads:
                f.write(">{}\n".format(readID.split("_")[0]))
                f.write("{}\n".format(sequence.seq))

            sampling_test(filename,reference,barcodes,types,cutsite)

            f2 = "".join(filename.split('.')[:-1]) + "_genotype.txt"
            f3 = f2.replace("_genotype.txt","_genotype_stats.txt")
            arguments = """awk '{print $11}' """ + f2 + " | sort | uniq -c > " + f3 
            
            process = Popen(args = arguments,
                            shell=True,
                            stdout=PIPE, stderr=PIPE)
            stdout, stderr = process.communicate()

            del(stderr)  

if __name__ == '__main__':
    main()
