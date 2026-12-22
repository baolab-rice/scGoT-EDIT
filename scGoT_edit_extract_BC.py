#!/usr/bin/env python3

## Use this script if the cell barcodes have not been collected from transcriptome
## Usage: python3 scGoT_edit_extract_BC.py <BARCODES> <FASTQ> > <BC>

import sys
from Bio import SeqIO

def main():

    BCs_reference = {}
    with open(sys.argv[1],'r') as f:
        for line in f:
            BCs_reference[line.strip()] = ""
    f.close()

    BCs_detected = []
    UMIs = {}
    for seq_record in SeqIO.parse(sys.argv[2],'fastq'):
        BC = seq_record.seq[:16]
        if BC in BCs_reference:
            BCs_detected.append(BC)
            UMIs[seq_record.id] = seq_record.seq[16:]

    # for BC in sorted(set(BCs_detected)):
    #     print(BC)

    for id, UMI in UMIs.items():
        print(">{}".format(id))
        print(UMI)

    

if __name__ == '__main__':
    main()
