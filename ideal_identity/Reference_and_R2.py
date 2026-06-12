# %%
reference = "GCATCTGACTCCTTGGAGAAGTCTGCCGTT"

same_scores = []
different_scores = []


from Bio.Align import PairwiseAligner
import csv
from concurrent.futures import ProcessPoolExecutor

def _extract_alignment_lines(alignment):
    fmt = format(alignment)
    lines = [line.rstrip() for line in fmt.splitlines() if line.strip()]
    if len(lines) < 3:
        raise RuntimeError(f"Unexpected alignment format:\n{fmt}")
    aligned_seq = lines[-3].split()[-1]
    match_line = lines[-2].strip()
    aligned_ref = lines[-1].split()[-1]
    return aligned_seq, match_line, aligned_ref

def align_pair(query, query_identifier, centroid, centroid_identifier, reference):
    aligner = PairwiseAligner()
    aligner.open_gap_score = -15
    aligner.extend_gap_score = -2
    aligner.mode = 'local'

    # Performs alignments
    alignment_q = aligner.align(query[30:100], reference)[0]
    alignment_c = aligner.align(centroid[30:100], reference)[0]

    # Gets alignment scores
    query_score = alignment_q.score
    centroid_score = alignment_c.score

    aligned_query_str, match_line_q, aligned_ref_q = _extract_alignment_lines(alignment_q)
    aligned_centroid_str, match_line_c, aligned_ref_c = _extract_alignment_lines(alignment_c)

    # Saves output info for future output
    fasta_query = f">Query Identifier R2: {query_identifier} | Score: {query_score}\n{aligned_query_str}"
    fasta_match_line = match_line_q
    fasta_reference = f"{aligned_ref_q}\n"

    fasta_centroid = f">Centroid Identifier R2: {centroid_identifier} | Score: {centroid_score}\n{aligned_centroid_str}"
    centroid_match_line = match_line_c
    centroid_reference = f"{aligned_ref_c}\n\n"

    return (
        fasta_query,
        fasta_match_line,
        fasta_reference,
        query_score,
        fasta_centroid,
        centroid_match_line,
        centroid_reference,
        centroid_score,
    )

# Gets info from other file
def processing(row, reference):
    query_identifier = row["Query Identifier"].strip().strip(",").split()[0]
    query = row["Query Sequence"].strip().strip(",").split()[0]

    centroid_identifier = row["Centroid Identifier"].strip().strip(",").split()[0]
    centroid = row["Centroid Sequence"].strip().strip(",").split()[0]

    return align_pair(query, query_identifier, centroid, centroid_identifier, reference)

def main():
    with open("/mnt/c/Users/andre/Downloads/R2_identified_sequences_0.9_0.95.csv", newline='') as input_f:
        reader = list(csv.DictReader(input_f))

# Runs faster
    with open("/mnt/c/Users/andre/Downloads/Reference_and_R2_alignment.txt", mode="w", newline='') as output:
        with ProcessPoolExecutor() as executor:
            results = executor.map(processing, reader, [reference] * len(reader))

            for result in results:
                (
                    fasta_query,
                    fasta_match_line,
                    fasta_reference,
                    query_score,
                    fasta_centroid,
                    centroid_match_line,
                    centroid_reference,
                    centroid_score,
                    #info,
                ) = result

                output.write(fasta_query + '\n')
                output.write(fasta_match_line + '\n')
                output.write(fasta_reference + '\n')
                output.write(fasta_centroid + '\n')
                output.write(centroid_match_line + '\n')
                output.write(centroid_reference + '\n')


if __name__ == "__main__":
    main()
