# Finding unique read ids in 0.9
# Repeat for 0.95 but replace files

from Bio import SeqIO

# Keeps count of overlapping read ids and unique read ids
match = 0
non_match = 0

vsearch_high_id = SeqIO.parse("Z:/gb20/baogroup/Andrea/VSEARCH/VSEARCH_R1_0.9_output.fasta", "fasta")
vsearch_low_id = SeqIO.parse("Z:/gb20/baogroup/Andrea/VSEARCH/VSEARCH_R1_0.88_output.fasta", "fasta")

# Organizes read ids and sequences as key-values
seq1 = {i.id: i.seq for i in vsearch_high_id}   # 0.9
seq2 = {j.id: j.seq for j in vsearch_low_id}    # 0.88

# Saves unique read ids in 0.9 to a file
with open("VSEARCH_Unique_Read_ID_0.9.fasta", "w") as f:
    for sequence_cluster, sequence in seq1.items():
        if sequence_cluster not in seq2:
            f.write(f"{sequence_cluster}\n")

###----------------------------------------------------------------------------------------------------------------###

# Saving Query Read Ids & Centroid Read Ids from ID = 0.88 - 0.90
# Repeat for 0.9 - 0.95 but replace files

# Creates "Hits" dictionary
info = {"Hits": []}

# Finds and stores query read ids and centroid read ids to "Hits" dictionary
with open(r"C:\Users\andre\Downloads\R1_0.9_output.uc", 'r') as input_file:
    for line in input_file:
        data = line.strip().split('\t')

        column_1 = data[0].strip()
        id_threshold = data[3]

        if column_1 == "H":
            if 90.0 <= float(id_threshold) <= 95.0:
                query_sequence = data[8]
                centroids = data[9]
                info["Hits"].append((query_sequence,centroids))

# Saves the read ids as a file
# Left column: Query Read Ids
# Right column: Centroid Read Ids
with open(r"C:\Users\andre\Downloads\VSEARCH_Read_ID_0.9_0.95.fasta", 'w') as f:
    for i, j in info["Hits"]:
        f.write(f"{i}, {j}\n") 

###----------------------------------------------------------------------------------------------------------------###

# Comparing read ids in 0.9 to read ids in 0.88
# Repeat for 0.95 and 0.9 but replace files

import csv

# Keep count of unique and overlapping read ids
low_id_count = 0
high_id_count = 0
total_overlapping_count = 0
#R1_R2_overlap = 0

# Create lists for overlapping read ids and unique read ids
found_in_both = []
only_in_high_id = []
only_in_lower_ids= []
#overlap_between_R1_R2 = []

# Reads each line in VSEARCH_Unique_Read_ID_0.9 fasta file
# Saves read ids as a set
with open("Z:/gb20/baogroup/Andrea/VSEARCH/VSEARCH_Unique_Read_ID_0.9.fasta", 'r') as file2:
    part_of_file2 = set(line.strip() for line in file2)

# Reads each line in R2 file and saves read ids as a list
# with open("Z:/gb20/baogroup/Andrea/D7_1_R66SRNP_S8_L001_R2_001.fastq", 'r') as R2_file:
 #   R2_centroids = []
  #  for i in R2_file:
  #      R2_centroids.append(i.id)

# Finds overlapping query read ids in 0.88 and unique read ids in 0.9 file
with open("Z:/gb20/baogroup/Andrea/VSEARCH/VSEARCH_Read_ID_0.88_0.9.fasta", 'r') as file1:
    for line in file1:
        line = line.strip()
        part_of_line1 = line.split(',')[0]
        if part_of_line1 in part_of_file2:
                found_in_both.append(part_of_line1)
                total_overlapping_count+=1


# Counts unique query read ids only found in 0.88
        else:
            low_id_count+=1
            only_in_lower_ids.append(part_of_line1)

# Compares overlap read ids in R1 (0.88-0.9) and read ids in R2
#for i in found_in_both:
 #   if i in R2_centroids:
  #      R1_R2_overlap+=1
   #     overlap_between_R1_R2.append(i)


# Finds unique read ids in 0.9 file by comparing query read ids (left column) in 0.88-0.9 read ids file
with open("Z:/gb20/baogroup/Andrea/VSEARCH/VSEARCH_Read_ID_0.88_0.9.fasta", 'r') as file1:
    parse1 = set(i.strip().split(',')[0] for i in file1)
    for line2 in part_of_file2:
        if line2 not in parse1:
            high_id_count += 1
            only_in_high_id.append(line2)

# Creates csv file and inputs all the info into a table    
with open("VSEARCH_Overlap_Read ID_0.88_0.9.csv", "w", newline="") as csv_file:
    write = csv.writer(csv_file)
    write.writerow (["ID", "Reads"])

    for i in found_in_both:
        write.writerow(["Found in both", i])

    for j in only_in_lower_ids:
        write.writerow(["Found only in lower IDs", j])

    for k in only_in_high_id:
        write.writerow(["Found only in high ID", k]) 

    #for l in overlap_between_R1_R2:
        #write.writerow(["Found between R1 and R2", l])

# Summary
    write.writerow (["Total found in only lower IDs (0.88): " +str(low_id_count)])
    write.writerow (["Total found in only high ID (0.9): " +str(high_id_count)])
    write.writerow (["Total overlapping count (0.88-0.9): " +str(total_overlapping_count)])
    #write.writerow(["Total overlapping count (R1 and R2): " + str(R1_R2_overlap)])

# Saves read ids from R2 as a file

###----------------------------------------------------------------------------------------------------------------###

with open("R2_ids.fasta", "w") as f:
    for i in SeqIO.parse(r"C:\Users\andre\Downloads\D7_1_R66SRNP_S8_L001_R2_001.fastq", "fastq"):
         f.write(i.id +"\n")

###----------------------------------------------------------------------------------------------------------------###

# Finding overlap of query and centroid read ids between 0.9-0.95 and R2
# Repeat for 0.88 - 0.9 but replace files

# Searches each read id line by line and saves as a set
with open (r"C:\Users\andre\Downloads\R2_ids.fasta", 'r' ) as file2:
    part_of_file2 = set(line.strip() for line in file2)


query_list = []
centroid_list = []
info = {"Overlap": []}

# Searches each query and centroid line by line in 0.9-0.95 file
with open(r"C:\Users\andre\Downloads\VSEARCH_Read_ID_0.9_0.95.fasta", 'r') as file1:
    for line in file1:
        query = line.split(',')[0].strip()
        centroid = line.split(',')[1].strip()
        
        if query in part_of_file2: 
             query_list.append((query, None))
        if centroid in part_of_file2:
            centroid_list.append((None, centroid))

info["Overlap"].extend(query_list)
info["Overlap"].extend(centroid_list)

with open(r"C:\Users\andre\Downloads\VSEARCH_goal2_R2_0.9_0.95.csv", "w", newline="") as csvFile:
    write = csv.writer(csvFile)
    write.writerow (["Query", "Centroid"])
    for i in info["Overlap"]:
         write.writerow(i)

###----------------------------------------------------------------------------------------------------------------###
# Saves sequences and identifers in R2 to a file

with open("mnt/c/Users/andre/Downloads/D7_1_R66SRNP_S8_L001_R2_001.fastq", 'r') as input, open("R2_info.fasta", 'w') as output:
    while True:
        id = input.readline()
        if not id:
            break
        
        seq = input.readline()
        plus = input.readline()
        quality = input.readline()

        output.write(f">{id[1:].strip()}\n")
        output.write(seq.strip() +"\n")
###----------------------------------------------------------------------------------------------------------------###

# Save overlapping identifiers and sequences in 0.9-0.95 and R2
# Repeat for 0.88-0.9 but replace files

clean_query = []
clean_centroid = []

with open(r"C:\Users\andre\Downloads\VSEARCH_goal2_R2_0.9_0.95.csv", mode='r', newline='') as f:
    csv_reader = csv.DictReader(f)

# Adds overlapping query identifiers and centroid identifiers to each of their own sets
    for row in csv_reader:
        query = row["Query"].strip().strip(",")
        centroid = row["Centroid"].strip().strip(",")
        if query:
            clean_query.append(query)
        if centroid:
            clean_centroid.append(centroid)

# Saves R2 identifer and sequence information
data = {}
with open(r"C:\Users\andre\Downloads\R2_info.fasta", 'r') as file:
    id = None
    seq = []
    for i in file:
       i = i.strip()
       if i.startswith(">"):
           if id is not None:
               data[id]= ''.join(seq)
           id = i[1:].split()[0]
           seq =[]
       else:
           seq.append(i)

    if id is not None:
       data[id]= ''.join(seq)

# Keeps all duplicates and keeps order
R1_query_list = [(i, data.get(i,"")) for i in clean_query]
R1_centroid_list = [(i, data.get(i, "")) for i in clean_centroid]


# Outputs R1 sequence information
with open(r"C:\Users\andre\Downloads\R2_identified_sequences_0.9_0.95.csv", 'w', newline='') as csvfile:
    write = csv.writer(csvfile)
    write.writerow (["Query Identifier", "Query Sequence", "Centroid Identifier", "Centroid Sequence"])
    for i, j in zip(R1_query_list, R1_centroid_list):
        write.writerow([i[0], i[1], j[0], j[1]])

###----------------------------------------------------------------------------------------------------------------###

# Pairwise alignment for id 0.9-0.95 and R2
# Repeat for 0.88-0.9 but replace files

from Bio.Align import PairwiseAligner
import csv
from multiprocessing import Pool, cpu_count
from functools import partial

# Read pairs from CSV file
pairs = []
with open("Z:/gb20/baogroup/Andrea/VSEARCH/R2_identified_sequences_0.9_0.95.csv", mode='r', newline='') as f:
    csv_reader = csv.DictReader(f)
    for row in csv_reader:
        query_identifier = row["Query Identifier"].strip().strip(",").split()[0]
        query = row["Query Sequence"].strip().strip(",").split()[0]
        centroid_identifer = row["Centroid Identifier"].strip().strip(",").split()[0]
        centroid = row["Centroid Sequence"].strip().strip(",").split()[0]
        pairs.append((query_identifier, query.upper(), centroid_identifer, centroid.upper()))

# Alignment function for a single pair
def align_pair(pair):
    query_identifier, query, centroid_identifer, centroid = pair

    # Creates a new aligner inside each process
    aligner = PairwiseAligner()

    #Found ideal gap penalty values
    #aligner.open_gap_score = -15
    #aligner.extend_gap_score = -2

    alignment = aligner.align(query, centroid)[0]
    result = f"> Query Identifier: {query_identifier} | Query: {query} | Centroid Identifier: {centroid_identifer} | Centroid: {centroid} | Score: {alignment.score}\n"
    result += str(alignment) + "\n\n"
    return result

# Break up amount that is processed at a time    
def chunked(iterable, size=10000):
    for i in range(0, len(iterable), size):
        yield iterable[i:i+size]

# Multiprocessing Pool to parallelize and helps the code run faster
if __name__ == "__main__":
    from multiprocessing import Pool, cpu_count

    chunk = 10000
    results = []

    with open("R2_pairwise_alignments_0.9_0.95_no_gap_penalty.txt", 'w') as out_file:
        for i in chunked(pairs, chunk):
            with Pool(min(4, cpu_count())) as pool:
                chunk_result = pool.map(align_pair, i)
                results.extend(chunk_result)

    # Write all alignments to a single output file
        out_file.writelines(results)

###----------------------------------------------------------------------------------------------------------------###

# Comparing CD-HIT ID = 0.95 and CD-HIT ID = 0.88

match = 0
non_match = 0

cdhit_high_id = SeqIO.parse("//wsl.localhost/Ubuntu/home/andre/scGenotyping/CDHIT_0.95_output.fastq", "fastq")
cdhit_low_id = SeqIO.parse("//wsl.localhost/Ubuntu/home/andre/scGenotyping/CDHIT_0.88_output.fastq", "fastq")

seq1 = {i.id: i.seq for i in cdhit_high_id}
seq2 = {j.id: j.seq for j in cdhit_low_id}

for sequence_cluster, sequence in seq1.items():
    if sequence_cluster in seq2:
        sequence2 = seq2[sequence_cluster]
        match +=1
    else:
        print(f" ID: {sequence_cluster} from ID = 0.95 not found in ID = 0.88")
        print("---------------")
        non_match +=1

for sequence_cluster, sequence2 in seq2.items():
    if sequence_cluster not in seq1:
        print(f" ID: {sequence_cluster} from ID = 0.88 not found in ID = 0.95")
        print("---------------")
        non_match +=1

print ("Number of sequences that are misaligned: " + str(non_match))
print ("Number of sequences that match: " + str(match))