# %%
# Pairwise alignment for id 0.9-0.95 and R2, id 0.9-0.95 and R1
# Repeat for 0.88-0.9 but replace files

from Bio.Align import PairwiseAligner
import csv
from multiprocessing import Pool, cpu_count

# Clean alignment
def format_alignment_nolabel(alignment):
    seq_centroid = alignment.target  
    seq_query = alignment.query 

    aligned_seq_centroid = []
    aligned_seq_query = []
    match_line = []

    for a, b in zip(seq_centroid, seq_query):
        aligned_seq_centroid.append(a)
        aligned_seq_query.append(b)
        if a == b:
            match_line.append('|')
        elif a == '-' or b == '-':
            match_line.append('-')
        else:
            match_line.append('.')

    return (
        ''.join(aligned_seq_query) + '\n' +
        ''.join(match_line) + '\n' +
        ''.join(aligned_seq_centroid)
    )

# Alignment for one R1/R2 pair
def align_pair(pair1, pair2):
    query_identifier1, query1, centroid_identifier1, centroid1 = pair1
    query_identifier2, query2, centroid_identifier2, centroid2 = pair2

    aligner = PairwiseAligner()
   # aligner.open_gap_score = -2
    #aligner.extend_gap_score = -0.5

    alignment1 = aligner.align(query1, centroid1)[0]
    alignment2 = aligner.align(query2, centroid2)[0]

    result = (
        f"> Query Identifier R1: {query_identifier1} | Query R1: {query1} | "
        f"Centroid Identifier R1: {centroid_identifier1} | Centroid R1: {centroid1} | "
        f"Score: {alignment1.score:.2f}\n"
        f"{format_alignment_nolabel(alignment1)}\n"
        f"> Query Identifier R2: {query_identifier2} | Query R2: {query2} | "
        f"Centroid Identifier R2: {centroid_identifier2} | Centroid R2: {centroid2} | "
        f"Score: {alignment2.score:.2f}\n"
        f"{format_alignment_nolabel(alignment2)}\n\n"
    )
    return result

# Read, chunk, and process with multiprocessing
if __name__ == "__main__":
    chunk_size = 100000
    chunks = []
    current_chunk = []

    file1 = "/mnt/c/Users/andre/Downloads/R1_identified_sequences_0.88_duplicates.csv"
    file2 = "/mnt/c/Users/andre/Downloads/R2_identified_sequences_0.88_duplicates.csv"
    output_file = "pairwise_alignments_0.88_duplicates.txt"

    with open(file1, 'r') as f1, open(file2, 'r') as f2, open(output_file, 'w') as out_file:
        reader1 = csv.DictReader(f1)
        reader2 = csv.DictReader(f2)

        for i, j in zip(reader1, reader2):
            query_identifier1 = i["Query Identifier"].strip().strip(",").split()[0]
            query1 = i["Query Sequence"].strip().strip(",").split()[0]
            centroid_identifier1 = i["Centroid Identifier"].strip().strip(",").split()[0]
            centroid1 = i["Centroid Sequence"].strip().strip(",").split()[0]

            query_identifier2 = j["Query Identifier"].strip().strip(",").split()[0]
            query2 = j["Query Sequence"].strip().strip(",").split()[0]
            centroid_identifier2 = j["Centroid Identifier"].strip().strip(",").split()[0]
            centroid2 = j["Centroid Sequence"].strip().strip(",").split()[0]

            current_chunk.append((
                (query_identifier1, query1, centroid_identifier1, centroid1),
                (query_identifier2, query2, centroid_identifier2, centroid2)
            ))

            if len(current_chunk) >= chunk_size:
                chunks.append(current_chunk)
                current_chunk = []

        if current_chunk:
            chunks.append(current_chunk)

        for idx, chunk in enumerate(chunks, 1):
            with Pool(min(4, cpu_count())) as pool:
                result = pool.starmap(align_pair, chunk, chunksize=100)
            out_file.writelines(result)
