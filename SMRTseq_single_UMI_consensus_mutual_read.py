from Bio import SeqIO, AlignIO
from Bio.Seq import Seq
from Bio.SeqRecord import SeqRecord
from Bio.Align import MultipleSeqAlignment
from Bio.Align.AlignInfo import SummaryInfo
from collections import Counter
import tempfile
import subprocess
import sys
import regex
import re 
import collections 
import time 
from subprocess import Popen, PIPE, check_output

def adaptor_trimming(readfile, adapter=["CAAGCAGAAGACGGCATACGAGAT","GATCTCGGTGGTCGCCGTATCATT"], max_edits=1): 

    """ As in the pilot data, we didn't observe shorter adaptor, this function 
    will focus on mismatch/gap tolenrence. To extract full length amplicon, use dual adaptor but with shorter bps."""

    #barcode_rc = str(Seq(barcode).reverse_complement()) 

    # shorten the adaptor length
    
    adapter_1 = adapter[0][-10:]
    adapter_2 = adapter[1][:10]
    adapter_rc_1 = str(Seq(adapter_1).reverse_complement()) # ATCTCGTATGCCGTCTTCTGCTTG
    adapter_rc_2 = str(Seq(adapter_2).reverse_complement()) 
    #print(adapter_1,adapter_2,adapter_rc_1,adapter_rc_2) # CATACGAGAT GATCTCGGTG ATCTCGTATG CACCGAGATC

    pair_1_start = f"(?b)({adapter_1}){{s<={max_edits}}}" # CATACGAGAT substitution only 
    pair_1_end = f"(?b)({adapter_2}){{s<={max_edits}}}" # GATCTCGGTG
    pair_2_start = f"(?b)({adapter_rc_2}){{s<={max_edits}}}"  # CACCGAGATC
    pair_2_end = f"(?b)({adapter_rc_1}){{s<={max_edits}}}" # ATCTCGTATG

    reads = SeqIO.parse(readfile,'fastq')

    global trim_file
    trim_file = readfile.replace('.fastq','_trimmed.fastq')

    correct_adaptor = 0

    with open(trim_file, "w") as out_handle:

        for record in reads:
            sequence = str(record.seq)
            # print(sequence[:100])

            match_start_1 = regex.search(pair_1_start, sequence)
            match_end_1 = regex.search(pair_1_end, sequence) 

            match_start_2 = regex.search(pair_2_start, sequence)
            match_end_2 = regex.search(pair_2_end, sequence)

            if match_start_1 and match_end_1:
                trimmed_seq = sequence[match_start_1.end():match_end_1.start()]
                trimmed_qual = record.letter_annotations["phred_quality"][match_start_1.end():match_end_1.start()]
                # print(record.id)
                # print(match_start_1)
                # print(sequence[match_start_1.start():match_start_1.end()])
                # print("+")
                # print(len(trimmed_seq))
            elif match_start_2 and match_end_2:
                trimmed_seq = str(Seq(sequence[match_start_2.end():match_end_2.start()]).reverse_complement())
                trimmed_qual = record.letter_annotations["phred_quality"][match_start_2.end():match_end_2.start()][::-1]  # reverse quality
                # print(record.id)
                # print(match_start_2)
                # print(sequence[match_start_2.start():match_start_2.end()])
                # print("-")
                # print(len(trimmed_seq))
            else:
                # print(record.id)
                # print("0")
                continue  # skip reads with no adapter match

            # Create a new trimmed record
            trimmed_record = SeqRecord(
                Seq(trimmed_seq),
                id=record.id,
                description=record.description,
                letter_annotations={"phred_quality": trimmed_qual}
            )

            # Write to output
            SeqIO.write(trimmed_record, out_handle, "fastq")
            correct_adaptor += 1

        print(correct_adaptor)
    
    out_handle.close()

def extract_UMI(readfile, barcode = "TCACTGGCGG", max_edits = 1):

    """ Instead of using pattern-based UMI consolidation, we'll simply group the reads."""
    # UMI = "[ATCG]{3}[CT]{1}[AG]{1}[ATCG]{3}[CT]{1}[AG]{1}[ATCG]{3}[CT]{1}[AG]{1}[ATCG]{3}"
    # UMI_regex = f"(?b)({UMI}){{e<={max_edits}}}"

    global reads 
    reads = SeqIO.parse(readfile,'fastq')

    global UMIfile
    UMIfile = readfile.replace('.fastq','_UMI.fastq')

    barcode_regex = f"(?b)({barcode}){{s<={max_edits}}}"

    UMI_stats = {}

    with open(UMIfile, "w") as out_handle:
        for record in reads:
            sequence = str(record.seq)[:50]
            UMI_end = regex.search(barcode_regex, sequence)

            if UMI_end:

                UMI = sequence[:UMI_end.start()]

                if len(UMI) > 16 and len(UMI) < 20: # 17-19 bp

                    UMI_qual = record.letter_annotations["phred_quality"][:UMI_end.start()]
                    UMI_stats[record.id] = [UMI, str(len(UMI)), str(len(record.seq))]

                    UMI_record = SeqRecord(
                    Seq(UMI),
                    id=record.id,
                    description=record.description,
                    letter_annotations={"phred_quality": UMI_qual}
                    )

                    # Write to output
                    SeqIO.write(UMI_record, out_handle, "fastq")

    out_handle.close()

    UMI_stats_file = readfile.replace('.fastq','_UMI_stats.csv')
    f = open(UMI_stats_file, 'w')
    f.write("ReadID,UMI,UMI Length,Read Length\n")
    for record_id in UMI_stats:
        f.write(record_id)
        f.write(",")
        f.write(UMI_stats[record_id][0])
        f.write(",")
        f.write(UMI_stats[record_id][1])
        f.write(",")
        f.write(UMI_stats[record_id][2])
        f.write("\n")
    f.close()

def cluster_UMI(UMIfile):

    global centroidsfile, centroidsidfile, ucfile

    centroidsfile = "".join(UMIfile.split('.')[:-1]).replace("_UMI","_centroids") 
    centroidsidfile = "".join(UMIfile.split('.')[:-1]).replace("_UMI","_centroids_ID.txt")  
    ucfile = "".join(UMIfile.split('.')[:-1]).replace("_UMI","_uc")  

    id = 0.9

    ## vsearch for UMI consolidation 
    arguments = ["/Users/mingmingcao/Desktop/Desktop_Ming/Programs/vsearch/vsearch-2.30.0-macos-universal/bin/vsearch \
                    --cluster_size {} \
                    --id {} \
                    --centroids {} \
                    --uc {} \
                    --minseqlength 16 \
                 "
                .format(UMIfile,
                        id,
                        centroidsfile,
                        ucfile)]
    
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


    arguments  = """awk '{if (NR%2==1) print substr($0,2);}' """ + centroidsfile + " > " + centroidsidfile

    process = Popen(args = arguments,
                    shell=True,
                    stdout=PIPE, stderr=PIPE)
    stdout, stderr = process.communicate()      

def group_UMI(UMIfile, ucfile):

    global UMI_clusterfile, readid_clusterfile
    UMI_clusterfile = "".join(UMIfile.split('.')[:-1]).replace("_UMI","_UMI_cluster.txt")
    readid_clusterfile = "".join(UMIfile.split('.')[:-1]).replace("_UMI","_readid_cluster.txt")

    C = {}
    H = {}

    with open(ucfile,'r') as f:
        lines = f.readlines()
        for line in lines:
            line_split = line.strip().split('\t')
            if line_split[0] == "C":
                C[line_split[8]] = [line_split[8]]
            if line_split[0] == "H":
                if line_split[9] not in H:
                    H[line_split[9]] = [line_split[8]]
                else:
                    H[line_split[9]].append(line_split[8])
    f.close()

    for readid in H.keys():
        if readid in C:
            for element in H[readid]:
                C[readid].append(element)
    
    with open(readid_clusterfile, "w") as out_handle:
        for cluster in C.keys():
            out_handle.write("{}\t{}\t{}\n".format(cluster,C[cluster],len(C[cluster])))
    out_handle.close()

    return C

def UMI_clustering(readfile):

    ######
    UMIfile = readfile.replace('.fastq','_UMI.fastq')
    centroidsidfile = "".join(UMIfile.split('.')[:-1]).replace("_UMI","_centroids_ID.txt")

    extract_UMI(readfile)
    cluster_UMI(UMIfile)
    clustered_reads = group_UMI(UMIfile, ucfile)

    return clustered_reads

def write_template_and_reads(records, template_path, reads_path):
    # Save longest read as template
    try:
        longest = max(records, key=lambda r: len(r.seq))
    except:
        print(records)
    
    # Save all reads as FASTQ
    with open(reads_path, "w") as reads_f:
        SeqIO.write(records, reads_f, "fastq")

    with open(template_path, "w") as tpl_f:
        longest.id = longest.id + "_tmp"
        SeqIO.write(longest, tpl_f, "fasta")

def generate_paf(reads_fastq, template_fasta, paf_file):
    
    cmd = [
        "minimap2",
        "-x", "splice",
        template_fasta,
        reads_fastq
    ]
    with open(paf_file, "w") as paf_out:
        subprocess.run(cmd, stdout=paf_out, check=True)

def run_racon(reads_fastq, overlaps_paf, template_fasta, output_fasta):
    
    cmd = [
        "racon",
        "-t", "4",              # number of threads
        #"--match", "2",
        #"--mismatch", "-4",
        "--gap", "-6",
        "--quality-threshold", "10",
        "--no-trimming",
        reads_fastq,
        overlaps_paf,
        template_fasta
    ]
    
    with open(output_fasta, "w") as out_f:
        subprocess.run(cmd, stdout=out_f, check=True)

def racon_consensus_pipeline(records, read_id="racon_consensus",temp_dir = "/Users/mingmingcao/Desktop/Col_LPA_SMRTseq/temp", counter=0):
    from tempfile import NamedTemporaryFile

    with NamedTemporaryFile(mode="w+", prefix=f"tpl_{counter}_", suffix=".fasta", dir=temp_dir, delete=False) as tpl_f, \
         NamedTemporaryFile(mode="w+", prefix=f"reads_{counter}_", suffix=".fastq", dir=temp_dir, delete=False) as reads_f, \
         NamedTemporaryFile(mode="w+", prefix=f"paf_{counter}_", suffix=".paf", dir=temp_dir, delete=False) as paf_f, \
         NamedTemporaryFile(mode="w+", prefix=f"out_{counter}_", suffix=".fasta", dir=temp_dir, delete=False) as out_f:
        
        #print("Creating FASTA and FASTQ files for each cluster...")
        write_template_and_reads(records, tpl_f.name, reads_f.name)
        #print("Running Minimap2...")
        generate_paf(reads_f.name, tpl_f.name, paf_f.name)
        #print("Running Racon...")
        run_racon(reads_f.name, paf_f.name, tpl_f.name, out_f.name)

        # Read consensus output
        try: 
            consensus_record = list(SeqIO.parse(out_f.name, "fasta"))[0]
            consensus_record.id = read_id
            return consensus_record
        except:
            pass

def filter_sequences_by_common_length_group(sequences, tolerance=100):
    lengths = [len(seq) for seq in sequences]

    groups = []
    for length in sorted(lengths):
        added = False
        for group in groups:
            if abs(group[0] - length) <= tolerance:
                group.append(length)
                added = True
                break
        if not added:
            groups.append([length])

    most_common_group = max(groups, key=len)

    return [seq for seq in sequences if len(seq) in most_common_group]

def consensus_read_generating(trim_file, clusters, max_len = 6000, min_reads_num = 3):

    reads = SeqIO.to_dict(SeqIO.parse(trim_file,'fastq'))

    read_length_file = "".join(trim_file.split('.')[:-1]).replace("_trimmed","_cluster_read_length.txt")

    cluster_with_seq = {}

    with open(read_length_file, 'w') as out_handle:

        out_handle.write("Cluster ID\tRead Lengths\n")

        for cluster in clusters:
            read_length_list = []
            if len(clusters[cluster]) > 2: 
                cluster_with_seq[cluster] = []
                for read in clusters[cluster]:
                    sequence = reads[read].seq
                    seq_len = len(sequence) 
                    if seq_len < max_len: # filter the potential recombined reads
                        cluster_with_seq[cluster].append(reads[read])
                        read_length_list.append(str(seq_len))

                out_handle.write("{}\t{}\n".format(cluster, ", ".join(read_length_list)))

    consensus_list = []
    consensus_dict = {}
    counter = 0
    for cluster in cluster_with_seq:
        if len(cluster_with_seq[cluster]) > min_reads_num:
            common_reads = filter_sequences_by_common_length_group(cluster_with_seq[cluster])
            if len(common_reads) > min_reads_num: # re-check the reads number in each cluster
            # print(cluster)
            # print(len(cluster_with_seq[cluster]))
                consensus_record = racon_consensus_pipeline(common_reads, counter = counter)
                if consensus_record:
                    consensus_list.append(consensus_record) 
                    consensus_dict[cluster] = consensus_record
                    counter += 1

    global consensus_file
    consensus_file = "".join(trim_file.split('.')[:-1]).replace("_trimmed","_consensus.fasta")
    consensus_stats = "".join(trim_file.split('.')[:-1]).replace("_trimmed","_consensus_stats.txt")

    with open(consensus_file, "w") as output_handle:
        SeqIO.write(consensus_list, output_handle, "fasta")

    with open(consensus_stats, "w") as output_handle:
        output_handle.write("Cluster\tReadIDs\tReadLength\tLongestRead\tConsensusLength\n")
        for consensus_cluster in consensus_dict:
            consensus = consensus_dict[consensus_cluster]
            cluster = consensus.name.split("_tmp")[0]
            sequence = consensus.seq
            output_handle.write("{}\t{}\t{}\t{}\t{}\n".format(consensus_cluster, \
                                                      ", ".join([record.id for record in cluster_with_seq[consensus_cluster]]), \
                                                      ", ".join([str(len(record.seq)) for record in cluster_with_seq[consensus_cluster]]), \
                                                      cluster, \
                                                        len(sequence)))

def UMI_trim_and_5end_append(consensus_file):

    append_seq = "AGCTTGACGTAGCTCGATGCTACGATCAGTTGCTAGGCTACGATGCTAGCGTACGTAGCTCGATCGATGTCAGTGCTAGTACGTCAGTACGTAGCATCGTAGCTAGCATCGATGCAGTACGTACAGTCGATGCTAGTGCATCGATCGTACGATGCGTAGCTAGTCGATCGTAGCTAGCGTACGTAGCTCGCGTACGATGCTAGTCGATCGTAGCGATGCATGCTAGCGTACGTAGCATCGATGCTAGCTAGTCGATCGTACGTAGCTAGCGTCGATCGATGCTAGCGTACGTAGCTAGCGTAGCTAGCATCGTAGCTACGATGCTAGCGTACGTAGCTAGCGTACGTAGCTCGTACGATCGTAGCTAGTCGATCGTAGCGATGCTAGCTAGCATCGTAGCTAGCTAGCGTAGCTAGCTAGCATCGATGCTAGCTAGCGTAGCGATCGTACGTAGCTAGCGTAGCTAGCTAGCGTACGTAGCTAGCGTACGTAGCTAGCTAGCTAGCATCGTAGCTAGCTAGCGTACGTAGCTAGCGTACGTAGCTAGCTAGCATCGTAGCTAGCGTACGTAGCTAGCGTACGTAGCTAGCTAGCATCGATGCTAGCTAGCGTAGCTAGCGTACGTAGCTAGTGCAGATCGTAGCTAGTCGTAGATCGACTG"

    processed_records = []
    for record in SeqIO.parse(consensus_file, 'fasta'):
        new_seq = append_seq + str(record.seq[18:])  # Trim UMI (first 18 bp) and append
        new_record = SeqRecord(Seq(new_seq), id=record.id + "-" + record.description.split(" ")[1], description=record.description)
        processed_records.append(new_record)

    global extend_file 
    extend_file = "".join(consensus_file.split('.')[:-1]).replace("_consensus","_consensus_extended.fasta")

    SeqIO.write(processed_records, extend_file, "fasta")

def consensus_aligning(reference, extend_file):
    
    global samfile
    samfile = "".join(extend_file.split('.')[:-1]).replace("_extended","_extended_aligned.sam")  

    arguments = ["minimap2 "
                "-x map-pb "
                "-a "
                "--secondary=yes "
                "-N 20 "
                "--end-bonus=100 "
                "--no-end-flt "
                "{} "
                "{} "
                "> {}".format(reference, extend_file, samfile)]
    
    process = Popen(args = arguments,
                    shell=True,
                    stdout=PIPE, stderr=PIPE)
    stdout, stderr = process.communicate() 

def large_delete_spliting(samfile, deletion_size=200):

    global large_deletions_file
    large_deletions_file = "".join(extend_file.split('.')[:-1]).replace("_extended","_extended_aligned_LDs.sam")  

    arguments = ["gawk ' \
        /^@/ {{ print; next }} \
        {{ \
            cigar = $6; \
            while (match(cigar, /[0-9]+D/)) {{ \
                n_val = substr(cigar, RSTART, RLENGTH - 1); \
                if (n_val + 0 > 200) {{ \
                    print; \
                    break; \
                }}   \
                cigar = substr(cigar, RSTART + RLENGTH); \
            }} \
        }}' {} > {}"
    .format(samfile, large_deletions_file)]

    process = Popen(args=arguments,
                    shell=True,
                    stdout=PIPE, stderr=PIPE)
    stdout, stderr = process.communicate()

    large_deletions_file_bam = "".join(extend_file.split('.')[:-1]).replace("_extended","_extended_aligned_LDs.bam")  

    arguments = ["samtools view -S -b {} \
                 | samtools sort -o {}"
    .format(large_deletions_file, large_deletions_file_bam)]

    process = Popen(args=arguments,
                    shell=True,
                    stdout=PIPE, stderr=PIPE)
    stdout, stderr = process.communicate()
    
    arguments = ["samtools index {}".format(large_deletions_file_bam)]

    process = Popen(args=arguments,
                    shell=True,
                    stdout=PIPE, stderr=PIPE)
    stdout, stderr = process.communicate()

def sam2fasta(large_deletions_file):

    large_deletions_fasta_file = "".join(large_deletions_file.split('.')[:-1]).replace("_aligned_LDs","_aligned_LDs.fasta")  

    arguments = ["samtools "
                 "fasta "
                "{} > {}"
    .format(large_deletions_file, large_deletions_fasta_file)]

    process = Popen(args=arguments,
                    shell=True,
                    stdout=PIPE, stderr=PIPE)
    stdout, stderr = process.communicate()

    original_ld_fasta_file = "".join(consensus_file.split('.')[:-1]).replace("_consensus","_consensus_LDsfiltered.fasta")  

    reads_LDs_from_sam = SeqIO.parse(large_deletions_fasta_file,'fasta')
    reads_from_consensus = SeqIO.parse(consensus_file,'fasta')

    LD_reads = [record.id.split("-")[1] for record in reads_LDs_from_sam]

    with open(original_ld_fasta_file, "w") as output_handle:
        for record in reads_from_consensus:
            if record.description.split(" ")[1] not in LD_reads:
                SeqIO.write(record, output_handle, "fasta")

    
def run_UMI_con(read_file, reference):

    start = time.time()
    # # Cluster w/UMI only
    # print("Processing {}...".format(read_file))
    # print("Trimming adaptors...")
    # adaptor_trimming(read_file)
    # print("Adaptor trimming is done.")
    # ####trim_file = read_file.replace('.fastq','_trimmed.fastq')
    # print("Clustering reads...")
    # clustered_reads = UMI_clustering(trim_file)
    # print("Reads are clustered.")
    # print("Generating consensus read...")
    # consensus_read_generating(trim_file, clustered_reads, min_reads_num = 4)
    # print("Consensus reads are generated.")
    # print("5' pad appending...")
    trim_file = read_file.replace('.fastq','_trimmed.fastq')
    global consensus_file
    consensus_file = "".join(trim_file.split('.')[:-1]).replace("_trimmed","_consensus.fasta")[1:]
    UMI_trim_and_5end_append(consensus_file)
    print("5' pad appended.")
    print("Aligning consensus to reference...")
    consensus_aligning(reference, extend_file)
    print("Consensus reads are aligned.")
    print("Spliting reads with large deletions...")
    large_delete_spliting(samfile)
    print("test")
    sam2fasta(large_deletions_file)
    print("Reads with large deletions (>200bp) are separated.")
    end = time.time()
    print(end - start)

if __name__ == "__main__":
    run_UMI_con(sys.argv[1], sys.argv[2])