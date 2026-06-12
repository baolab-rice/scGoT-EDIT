# %%

import multiprocessing

with open(r"/mnt/c/Users/andre/Downloads/R1_R2_pairwise_alignments_0.88_0.9.txt") as input:

    # Ignores empty lines in the previous file
    lines = [line for line in input.readlines() if line.strip()!=""]
         
# Each alignment block (4 lines) is represented as a chunk
chunk_size = 4
chunks = [lines[i:i + chunk_size] for i in range(0, len(lines), chunk_size)]

def process_quick(chunk):
    result = []
    individual_gap_count = 0
    section_gap_count = 0
    block_has_gaps = False
    in_section_gap = False


    # Processes lines in increments of _ chunks at a time
    line = chunk[0]

    if line.startswith("> Query Identifier R2:"):
        result.append(line)

        query = chunk[1].strip()
        trimmed_query = query[30:-30]
        result.append(trimmed_query + "\n")

        match_line = chunk[2].strip()
        trimmed_match_line = match_line[30:-30]

        # Resets gap counting for each chunk
        individual_gap_count = 0
        section_gap_count = 0
        in_section_gap = False

        # Counts number of individual gaps in each alignment block
        for match in trimmed_match_line:
            if match == "-":
                individual_gap_count+=1

                # Considers the first gap as a section full of gaps
                if not in_section_gap:
                    section_gap_count+=1

                    # Stays in the gap section
                    in_section_gap = True
                    block_has_gaps = True

                    # Not in the gap section anymore
            else:
                in_section_gap = False

        result.append(trimmed_match_line + "\n")

        centroid = chunk[3].strip()
        trimmed_centroid = centroid[30:-30]
        result.append(trimmed_centroid + "\n")

        result.append(f"Number of gap sections: {section_gap_count}\n")
        result.append(f"Number of individual gaps: {individual_gap_count}\n\n")
            
            # Increments number of blocks that have gaps
        if block_has_gaps:
            return 1, 0, result

            # Increments number of blocks that have no gaps
        else:
            return 0, 1, result
            
    # Returns nothing for blocks that don't start with "> Query Identifier R2:"
    return 0,0, []

# Processes info into smaller batches
def process_in_batches(batch):
    results = []
    for chunk in batch:
        results.append(process_quick(chunk))
    return results

# Splits 10 chunks per batch
batch_size = 10
batches = [chunks[i:i + batch_size] for i in range(0, len(chunks), batch_size)]

# Processes batches in parallel
with multiprocessing.Pool(processes = 4) as pool:
     results= pool.map(process_in_batches, batches)

# Compresses the list of results from each batch
results = [item for sublist in results for item in sublist]

# Sums up the previously returned values
total_with_gaps = sum(item[0] for item in results)
total_without_gaps = sum(item[1] for item in results)

# Compresses list of results from each process
compress_results = [line for _,_, lines in results for line in lines]
compress_results.append(f"Total aligned pairs with gaps: {total_with_gaps}\n")
compress_results.append(f"Total aligned pairs without gaps: {total_without_gaps}")

# Outputs results in a file
with open(r"/mnt/c/Users/andre/Downloads/R2_0.88_0.9_show_gaps.txt", "w") as output:
    output.writelines(compress_results)