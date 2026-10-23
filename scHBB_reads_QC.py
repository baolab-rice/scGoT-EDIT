## Software requirements:
### - trimmomatic >= 0.39

## Input requirements: 
### - read1.fq or .fq.gz
### - read2.fq or .fq.gz

## Output:
### Trimmed read1.fq & read2.fq

import os
from subprocess import Popen, PIPE

def protected_sliding_window(fastq, window, threshold, protect):
    """
    Trimmomatic-style SLIDINGWINDOW:<window>:<threshold>, except windows
    starting before position `protect` are never evaluated, so the first
    `protect` bp of every read are exempt from quality trimming.
    Cuts at the start of the first failing window (Phred+33). Edits in place.
    """
    tmp = fastq + ".tmp"
    with open(fastq) as fin, open(tmp, "w") as fout:
        while True:
            header = fin.readline()
            if not header:
                break
            seq = fin.readline().rstrip("\n")
            plus = fin.readline()
            qual = fin.readline().rstrip("\n")

            scores = [ord(c) - 33 for c in qual]
            cut = len(seq)
            for i in range(protect, len(scores) - window + 1):
                if sum(scores[i:i + window]) < threshold * window:
                    cut = i
                    break
            fout.write(header + seq[:cut] + "\n" + plus + qual[:cut] + "\n")
    os.replace(tmp, fastq)

def trim_reads(read,adaptors,pars):

    # adaptors: ILLUMINACLIP:{}/:2:30:10
    threads = 4

    # PROTECTEDWINDOW:<window>:<quality>:<protect_bp> is not a Trimmomatic step;
    # it is applied after Trimmomatic by protected_sliding_window()
    protected = [p for p in pars.split() if p.startswith("PROTECTEDWINDOW:")]
    pars = " ".join(p for p in pars.split() if not p.startswith("PROTECTEDWINDOW:"))

    if ".gz" in read:
        read.replace(".gz","")
    read_trimmed = "".join(read.split('.')[:-1]) + "_trimmed." + read.split('.')[-1]
    # print(read_trimmed)
   
    # Becaouse of forcely merging, we need to keep as long as read1 & read2
    arguments = ['trimmomatic SE -threads {} {} {} {} {}'  
                .format(threads,
                        read,
                        read_trimmed,
                        adaptors,
                        pars)]
    
    process = Popen(args = arguments,
                    shell=True,
                    stdout=PIPE, stderr=PIPE)
    stdout, stderr = process.communicate()
    #print(stderr,stdout)
    del(stderr)

    for p in protected:
        window, threshold, protect = map(int, p.split(":")[1:])
        protected_sliding_window(read_trimmed, window, threshold, protect)

    return read_trimmed

def run_QC(read1, read1_pars, read2, read2_adaptors, read2_pars):

    read1_trimmed = trim_reads(read1, "", read1_pars)
    read2_trimmed = trim_reads(read2, read2_adaptors, read2_pars)
    #print(read1_trimmed, read2_trimmed)

    return read1_trimmed, read2_trimmed

