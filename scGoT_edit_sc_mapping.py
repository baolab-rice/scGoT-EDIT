import pandas as pd
import re

_DNA_RE = re.compile(r'[ACGTacgt]+')

def _extract_dna(s):
    """Return the leading DNA-only characters from a barcode string.
    e.g. 'AAACCAAAGGGTCTCG-1_2' → 'AAACCAAAGGGTCTCG'
    """
    s = s.strip().strip('"')
    m = _DNA_RE.match(s)
    return m.group().upper() if m else ""

## For normal csv
def read_csv(filename):

    if filename != None:

        barcodes = []

        with open(filename,'r') as f:
            next(f)
            for line in f:
                bc = _extract_dna(line.split(',')[0])
                if bc:
                    barcodes.append(bc)
        f.close()

        return barcodes

    else:
        return None

## For text file
def read_txt(filename):

    barcodes = []

    with open(filename,'r') as f:
        for line in f:
            bc = _extract_dna(line.strip())
            if bc:
                barcodes.append(bc)
    f.close()

    return barcodes

def read_fastq(filename):

    read_dict = {}
    n = 0

    with open(filename,'r') as f:
        for line in f:
            line = line.strip()
            if n%4 == 0:
                ID = line.split(' ')[0]
                read_dict[ID] = ""
            elif  n%4 == 1:
                if read_dict[ID] == "":
                    read_dict[ID] = line
                elif len(read_dict[ID]) < len(line):
                    read_dict[ID] = line
            n += 1
    f.close()
    
    return read_dict

def read_read1(filename):

    read_dict = {}
    n = 0

    with open(filename,'r') as f:
        for line in f:
            line = line.strip()
            if n%4 == 0:
                ID = line.split(' ')[0]
            elif  n%4 == 1:
                bc = line[:16]
                UMI = line[16:]
                newID = ID + " " + UMI
                if bc not in read_dict:
                    read_dict[bc] = []
                    # read_dict[bc].append(ID)
                    read_dict[bc].append(newID)
                else:
                    # read_dict[bc].append(ID)
                    read_dict[bc].append(newID)
            n += 1
    f.close()

    return read_dict

def map_reads(barcodes, read1, read2):
    
    n = 0
    m = 0
    l = 0

    genotyping_reads = {}
    for barcode in barcodes:
        genotyping_reads[barcode] = []
        if barcode in read1.keys():
            for newID in read1[barcode]:
                ID = newID.split(" ")[0]
                UMI = newID.split(" ")[1]
                if ID in read2.keys():
                    genotyping_reads[barcode].append(read2[ID] + "_" + UMI)
                    n += 1
                else:
                    m += 1
                l += 1

    # print(n,m,l)

    return genotyping_reads

def run_sc_mapping(bc,fq1,fq2):

    if ".txt" in bc:
        barcodes = read_txt(bc)
    elif ".csv" in bc:
        barcodes = read_csv(bc)

    read1 = read_read1(fq1)
    read2 = read_fastq(fq2)
    genotyping_reads = map_reads(barcodes, read1, read2)

    return genotyping_reads


