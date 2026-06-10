## Software requirements:
### - trimmomatic >= 0.39

## Input requirements: 
### - read1.fq or .fq.gz
### - read2.fq or .fq.gz

## Output:
### Trimmed read1.fq & read2.fq

from subprocess import Popen, PIPE

def trim_reads(read,adaptors,pars):

    # adaptors: ILLUMINACLIP:{}/:2:30:10
    threads = 4 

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
    # print(stderr,stdout)
    del(stderr)   

    return read_trimmed

def run_QC(read1, read1_pars, read2, read2_adaptors, read2_pars):

    read1_trimmed = trim_reads(read1, "", read1_pars)
    read2_trimmed = trim_reads(read2, read2_adaptors, read2_pars)

    return read1_trimmed, read2_trimmed

