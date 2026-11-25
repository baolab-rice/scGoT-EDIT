from Bio import SeqIO
import sys
import re 
import collections 
from subprocess import Popen, PIPE, check_output
from scGoT_edit_sc_mapping import read_fastq
from scGoT_edit_sc_mapping import run_sc_mapping
from scGoT_edit_autoassign import extract_bc

def extract_UMI(readfile):

    UMIfile = "".join(readfile.split('.')[:-1]) + "_UMI." + readfile.split('.')[-1]

    arguments = """awk '{if (NR%4==1) print; if (NR%4==2) print substr($0,17); if (NR%4==3) print; if (NR%4==0) print substr($0,17);}' """ + readfile + " > " + UMIfile
   
    # output = check_output(arguments,shell=True)

    process = Popen(args = arguments,
                    shell=True,
                    stdout=PIPE, stderr=PIPE)
    stdout, stderr = process.communicate()

    del(stderr)   

    return UMIfile

def cluster_UMI(UMIfile):

    centroidsfile = "".join(UMIfile.split('.')[:-1]).replace("_UMI","_centroids.fasta")  

    id = 0.8

    ###!!! HARDCODED
    arguments = ["/Users/mingmingcao/Desktop/Programs/vsearch/vsearch-2.22.1-macos-aarch64/bin/vsearch \
                    --cluster_size {} \
                    --id {} \
                    --centroids {} \
                    --minseqlength 12"
                .format(UMIfile,
                        id,
                        centroidsfile)]
    
    process = Popen(args = arguments,
                    shell=True,
                    stdout=PIPE, stderr=PIPE)
    stdout, stderr = process.communicate()  

    ###!!! BYTES to SRTING
    logfile = "".join(UMIfile.split('.')[:-1]) + "_UMI_consolidation.log"

    f = open(logfile,'w')
    f.write(str(stdout))
    f.write(str(stderr))
    f.close()

    centroidsidfile = "".join(UMIfile.split('.')[:-1]).replace("_UMI","_centroids_ID.txt")  

    arguments  = """awk '{if (NR%2==1) print substr($0,2);}' """ + centroidsfile + " > " + centroidsidfile

    process = Popen(args = arguments,
                    shell=True,
                    stdout=PIPE, stderr=PIPE)
    stdout, stderr = process.communicate()      

    return centroidsidfile

def read1_uc_file(filename):
    # vsearch cluster membership table (--uc) for read 1 clustering
    return "".join(filename.split('.')[:-1]).replace("trimmed","_clusters.uc")

def cluster_read1(filename, uc=False):

    centroidsfile = "".join(filename.split('.')[:-1]).replace("trimmed","_centroids.fasta")

    id = 0.9

    arguments = ["/Users/mingmingcao/Desktop/Desktop_Ming/Programs/vsearch/vsearch-2.30.0-macos-universal/bin/vsearch \
                    --cluster_size {} \
                    --id {} \
                    --centroids {} \
                    --minseqlength 28"
                .format(filename,
                        id,
                        centroidsfile)]

    ## Optionally record which reads fall into which cluster (needed for read 2 consensus)
    if uc:
        arguments[0] += " --uc {}".format(read1_uc_file(filename))
    
    process = Popen(args = arguments,
                    shell=True,
                    stdout=PIPE, stderr=PIPE)
    stdout, stderr = process.communicate()  

    ###!!! BYTES to SRTING
    logfile = "".join(filename.split('.')[:-1]) + "_consolidation.log"

    f = open(logfile,'w')
    f.write(str(stdout))
    f.write(str(stderr))
    f.close()

    centroidsidfile = "".join(filename.split('.')[:-1]).replace("trimmed","_centroids_ID.txt")  

    arguments  = """awk '{if (NR%2==1) print substr($0,2);}' """ + centroidsfile + " > " + centroidsidfile

    process = Popen(args = arguments,
                    shell=True,
                    stdout=PIPE, stderr=PIPE)
    stdout, stderr = process.communicate()      

    return centroidsidfile
    

def read_IDs(filename):
    IDs = []
    with open(filename,'r') as f:
        for line in f:
            IDs.append("@" + line.strip())
    f.close()
    return IDs

def output_clusteredUMIs(IDs, reads, outputfile):

    f = open(outputfile,'w')
    IDs = sorted(IDs)
    reads_sorted = collections.OrderedDict(sorted(reads.items()))

    keys = list(reads_sorted.keys())

    keys_filtered = list(set(IDs) & set(keys))

    for key in keys_filtered:
        f.write(key)
        f.write("\n")
        f.write(reads[key])
        f.write("\n")
        f.write("+")
        f.write("\n")
        f.write("N"*len(reads[key])) 
        f.write("\n") 
    f.close()

def output_clusteredreads(bc, clusteredUMIs, read2, outputfile):

    mapped_reads = run_sc_mapping(bc, clusteredUMIs, read2)

    f = open(outputfile,'w') 
    for bc in mapped_reads:
        for read in mapped_reads[bc]:
            UMI = read.split("_")[1]
            f.write(">" + bc + "_" + UMI)
            f.write("\n")
            f.write(read.split("_")[0])
            f.write("\n")

def run_UMI_con(bc, read1_trimmed, read2_trimmed, uc=False, centroid_read2=True):

    ## Cluster w/UMI only
    # read1_UMI = extract_UMI(read1_trimmed)
    # centroids = cluster_UMI(read1_UMI)

    ## Cluster w/cellBC + UMI

    centroids = cluster_read1(read1_trimmed, uc=uc)

    IDs = read_IDs(centroids)
    reads = read_fastq(read1_trimmed)

    clusteredUMIfile = read1_trimmed.replace("_trimmed", "_clusteredRead1") 
    output_clusteredUMIs(IDs, reads, clusteredUMIfile)

    if bc == "auto":
        bc = extract_bc(clusteredUMIfile)

    ## Read 2 of each cluster's centroid only; skip when the caller builds its own read 2
    ## (e.g. scHBB_read_consensus), since this loads the whole read 2 file
    if not centroid_read2:
        return None, bc

    clusteredreadfile = "".join(read1_trimmed.split('.')[:-1]).replace("_trimmed", "_clusteredRead2.fasta")
    output_clusteredreads(bc, clusteredUMIfile, read2_trimmed, clusteredreadfile)

    return clusteredreadfile, bc

# def run_UMI_con_long(bc, reads):

#     # HARD-CODED
#     index = "TCCGATCT"

#     seq_records = SeqIO.parse(reads, "fastq")

#     for seq_record in seq_records:
#         res = re.search(index, str(seq_record.seq))
#         if res != None:
#             start = res.end()
#             BC = seq_record.seq[start:start+28]
#             UMI = seq_record.seq[start+16:start+28]
#             res = None
            
#             print(BC,UMI)

#     return 0

#     # read_UMI = 

#     # clusteredUMIfile = read1_trimmed.replace("_trimmed", "_clusteredUMI") 

#     # return clusterreadfile

if __name__ == "__main__":
    run_UMI_con(sys.argv[1],sys.argv[2],sys.argv[3])
