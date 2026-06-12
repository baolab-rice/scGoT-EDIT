# %%
import multiprocessing

def process_quick(chunk):
    result = []
    individual_gap_count = 0
    section_gap_count = 0
    in_section_gap = False


    # Processes 1 chunk consisting header, query, match, and centroid
    line = chunk[0]

    if line.startswith("> Query Identifier R2:"):
        result.append(line)

        query = chunk[1].strip()
        trimmed_query = query[30:-30]
        result.append(trimmed_query + "\n")

        match_line = chunk[2].strip()
        trimmed_match_line = match_line[30:-30]
        result.append(trimmed_match_line + "\n")

        centroid = chunk[3].strip()
        trimmed_centroid = centroid[30:-30]
        result.append(trimmed_centroid + "\n")

        # Counts number of individual gaps in each alignment block
        for match in trimmed_match_line:
            if match == "-":
                individual_gap_count+=1

                # Considers the first gap as a section full of gaps
                if not in_section_gap:
                    section_gap_count+=1

                    # Stays in the gap section
                    in_section_gap = True

                    # Not in the gap section anymore
            else:
                in_section_gap = False

        result.append(f"Number of gap sections: {section_gap_count}\n")
        result.append(f"Number of individual gaps: {individual_gap_count}\n\n")
            
        # Increments number of blocks that have gaps
        if section_gap_count > 0:
            return 1, 0, result

        # Increments number of blocks that have no gaps
        else:
            return 0, 1, result
            
    # Returns nothing for blocks that don't start with "> Query Identifier R2:"
    return 0, 0, []

def chunk_generator(file_path, chunk_size=4):
    #Yield chunks of chunk_size from file.#
    with open(file_path, 'r') as f:
        chunk = []
        for line in f:
            if line.strip():
                chunk.append(line)
                if len(chunk) == chunk_size:
                    yield chunk
                    chunk = []
        # If leftover lines exist and are a full chunk, yield them
        if len(chunk) == chunk_size:
            yield chunk

if __name__ == "__main__":
    input_file = r"/mnt/c/Users/andre/Downloads/pairwise_alignments_0.88_duplicates.txt"
    output_file = "R2_0.88_duplicates_show_gaps.txt"


    total_with_gaps = 0
    total_without_gaps = 0

    with multiprocessing.Pool(processes=multiprocessing.cpu_count()) as pool, open(output_file, "w") as output:
        for with_gaps, without_gaps, lines in pool.imap(process_quick, chunk_generator(input_file)):
            total_with_gaps += with_gaps
            total_without_gaps += without_gaps
            output.writelines(lines)

        output.write(f"Total aligned pairs with gaps: {total_with_gaps}\n")
        output.write(f"Total aligned pairs without gaps: {total_without_gaps}\n")