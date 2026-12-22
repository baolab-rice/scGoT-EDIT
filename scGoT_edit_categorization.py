from pickle import TRUE
import sys
import re
from collections import Counter
from scGoT_edit_sc_mapping import read_csv
from scGoT_edit_visualization import distribute_genotype_groups
from Bio import SeqIO

### Usage: python3 scGoT_edit_categorization.py SAM scBC
## Known bugs
## -pre-defined LD/LD -> 0 -> should be not in the figure

def read_sam(filename, types_dict):
    
    IDs = {}
    with open(filename,'r') as f:
        for line in f:
            newline = line.split('\t')
            if len(newline) > 7:
                # ID = newline[0]
                name = newline[0].split("_")
                ID = name[0]
                # Clonal and sampled reads have no UMI in their name
                UMI = name[1] if len(name) > 1 else ""
                cigar = newline[5]
                if cigar == "*":continue
                # Secondary alignment (flag 0x100): minimap2 writes SEQ as "*"
                if int(newline[1]) & 0x100:continue
                seq = newline[9]
                mstart = int(newline[3])
                # POS = 0 -> unmapped
                if mstart != 0:
                    if ID not in IDs:
                        # IDs[ID] = {"reads":[[mstart,cigar,seq]],"allele":[]}
                        IDs[ID] = {"reads":[[mstart,cigar,seq,UMI]],"allele":[]}
                        for key in types_dict.keys():
                            IDs[ID]["allele"].append([0,key,[]])
                    else:
                        # IDs[ID]["reads"].append([mstart,cigar,seq])
                        IDs[ID]["reads"].append([mstart,cigar,seq,UMI])

    return IDs

def classify_HDR_and_Unmod(seq, types_dict):

    for key, value in types_dict.items():
        if re.search(value, seq):
            return key

def record_allele_read(cell, label, read, op_index=None):
    
    mstart, cigar, seq = read[:3]
    cell["allele_reads"].setdefault(label, Counter())[(seq, mstart, cigar, op_index)] += 1

def next_to_large_deletion(poses, i, max_gap=10):

    ## A small indel followed closely by a large N is part of that deletion's junction (71M8I7M266N...)
    matched = 0
    for length, op in poses[i + 1:]:
        if op == "N":
            return int(length) >= 50 and matched <= max_gap
        if op in ("S", "H"):
            return False
        if op in ("M", "=", "X"):
            matched += int(length)
    return False

def classify_Unmod_LD_LI_and_SI(sams, cutsite, types_dict, pattern_pos, reference=None):

    from scGoT_edit_base_editing import _extract_target_region

    pattern_pos_start = int(pattern_pos.split(":")[0])
    pattern_pos_end = int(pattern_pos.split(":")[1])

    flags = list(types_dict.keys())

    ## -tp sequence of the reads not in -t -> SNP_<pos><ref>><alt> (SNP_138G>A), shared by all cells
    SNP_types = {}
    if reference == None:
        print("[scGoT-edit Genotyping][Note: no reference given; reads not matching -t are dropped, not called SNP.]")
    else:
        ref_pattern = reference[pattern_pos_start - 1:pattern_pos_end]

    def SNP():
        if reference == None:
            return
        target = _extract_target_region(seq, mstart, cigar, pattern_pos_start, pattern_pos_end)
        ## Can't be compared base by base: not spanning -tp, or a gap or N inside it
        if re.search("[-N]", target) or target == ref_pattern or target in types_dict.values():
            return
        if target not in SNP_types:
            diffs = [str(pattern_pos_start + i) + b + ">" + a for i, (a, b) in enumerate(zip(target, ref_pattern)) if a != b]
            SNP_types[target] = "SNP_" + "_".join(diffs)
        pattern = SNP_types[target]
        if pattern not in sams[key1]["SNP_type"]:
            sams[key1]["SNP_type"][pattern] = [1,[UMI]]
        else:
            sams[key1]["SNP_type"][pattern][0] += 1
            sams[key1]["SNP_type"][pattern][1].append(UMI)
        record_allele_read(sams[key1], pattern, read)

    def HDR_and_SCD(seq):
        flag = classify_HDR_and_Unmod(seq, types_dict)
        if flag == None:
            SNP()
            return
        try:
            index = flags.index(flag)
            # Will change the nested functions
            sams[key1]["allele"][index][0] += 1
            sams[key1]["allele"][index][2].append(UMI)
            record_allele_read(sams[key1], flag, read)
        except:
            pass

    def In_and_Out(num):
        if num % 3 == 0:
            return "SI_In"
        else:
            return "SI_Out"

    for key1,value in sams.items():
        sams[key1]["SI_type"] = {}
        sams[key1]["L_type"] = {}
        sams[key1]["SNP_type"] = {}
        sams[key1]["allele_reads"] = {}
        N_types = {}

        for read in value["reads"]:    
            mstart = int(read[0])
            cigar = read[1]
            seq = read[2]
            UMI = read[3]

            ## Only a leading soft clip shifts the read relative to the reference
            soft_clip = re.match(r"(?:\d+H)?(\d+)S", cigar)
            soft_clip = int(soft_clip.group(1)) if soft_clip else 0
            seq_start = max(pattern_pos_start - mstart - 10 + soft_clip, 0)
            seq_end = max(pattern_pos_end - mstart + 11 + soft_clip, 0)
            seq_pattern = seq[seq_start:seq_end]


            ## Perfect matching cigar but some INDEL may happen beyond the cutsite
            if re.search('[NDI]',cigar) == None:
                HDR_and_SCD(seq_pattern)
            else:
                p = re.compile("[A-Z]")
                start = 0
                poses = []
                for match in p.finditer(cigar):
                    poses.append((cigar[start:match.start()],match.group()))
                    start = match.start() + 1
                for i in range(len(poses)):
                    pos = poses[i]
                    ## LD if N >= 50, small deletion if N < 50
                    if pos[1] == "N":
                        # Define cutpos_pre as where to start a gene modification 
                        # Define cutpos_post as where to end a gene modification
                        cutpos_post = int(mstart) + int(poses[i][0])
                        for j in range(i):
                            # Earlier clips and insertions don't move along the reference
                            if poses[j][1] not in ("S", "H", "I"):
                                cutpos_post += int(poses[j][0])
                        cutpos_pre = cutpos_post - int(poses[i][0])

                        # to correct base shifting from minimap2
                        ## still have an issue that always have a preference to the first encounter
                        N_pattern = "N" + "-" + str(pos[0])
                        if N_pattern not in N_types:
                            N_types[N_pattern]= [cutpos_pre, cutpos_post]
                        else:
                            if N_types[N_pattern][0] != cutpos_pre:
                                if abs(N_types[N_pattern][0] - cutpos_pre) <= 10:
                                    cutpos_pre = N_types[N_pattern][0]
                                    cutpos_post = N_types[N_pattern][1]
                                else: pass
                            else: pass

                        if int(pos[0]) >= 50:
                            ## LD
                            ## Pattern of a LD: LD-[bp]_Start:End
                            pattern = "LD" + "-" + str(pos[0]) + "_" + str(cutpos_pre) + ":" + str(cutpos_post)
                            if pattern not in sams[key1]["L_type"]:
                                sams[key1]["L_type"][pattern] = [1,[UMI]]
                            else:
                                sams[key1]["L_type"][pattern][0] += 1
                                sams[key1]["L_type"][pattern][1].append(UMI)
                            record_allele_read(sams[key1], pattern, read)
                        else:
                            pattern = "-" + str(pos[0]) + "_" + str(cutpos_pre) + ":" + str(cutpos_post)
                            if pattern not in sams[key1]["SI_type"]:
                                sams[key1]["SI_type"][pattern] = [1,[UMI]]
                            else:
                                sams[key1]["SI_type"][pattern][0] += 1
                                sams[key1]["SI_type"][pattern][1].append(UMI)
                            record_allele_read(sams[key1], In_and_Out(int(pos[0])) + pattern, read, i)
                        break
                    ## Small deletion or insertion
                    elif re.match('[DI]',pos[1]):
                        cutpos_post = int(mstart) + int(poses[i][0])
                        for j in range(i):
                            # Earlier clips and insertions don't move along the reference
                            if poses[j][1] not in ("S", "H", "I"):
                                cutpos_post += int(poses[j][0])
                        cutpos_pre = cutpos_post - int(poses[i][0])
                        ## INDEL around the cutsite
                        ############## 3rd need more considerations here
                        if cutpos_pre <= cutsite + 5 and cutpos_post >= cutsite - 5:
                            if int(pos[0]) < 50 and next_to_large_deletion(poses, i):
                                continue
                            if re.match('[I]',pos[1]) and int(pos[0]) >= 50:
                                # sams[key1]["allele"][1][0] += 1
                                pattern = "LI" + "+" + str(pos[0]) + "_" + str(cutpos_pre) + ":" + str(cutpos_post)
                                if pattern not in sams[key1]["L_type"]:
                                    sams[key1]["L_type"][pattern] = [1,[UMI]]
                                else:
                                    sams[key1]["L_type"][pattern][0] += 1
                                    sams[key1]["L_type"][pattern][1].append(UMI)
                                record_allele_read(sams[key1], pattern, read)
                            else:
                                if pos[1] == "D":
                                    pattern = "-" + str(pos[0]) + "_" + str(cutpos_pre) + ":" + str(cutpos_post)
                                elif pos[1] == "I":
                                    pattern = "+" + str(pos[0]) + "_" + str(cutpos_pre) + ":" + str(cutpos_post)

                                if pattern not in sams[key1]["SI_type"]:
                                    sams[key1]["SI_type"][pattern] = [1,[UMI]]
                                else:
                                    sams[key1]["SI_type"][pattern][0] += 1
                                    sams[key1]["SI_type"][pattern][1].append(UMI)
                                record_allele_read(sams[key1], In_and_Out(int(pos[0])) + pattern, read, i)
                            break
                    if i == len(poses) - 1:
                        HDR_and_SCD(seq_pattern)

        if sams[key1]["SI_type"] != {}:
            for pattern in sams[key1]["SI_type"]:
                SI_type = In_and_Out(int(re.split("_", re.split("[+-]", pattern)[1])[0])) + pattern
                SI_count = int(sams[key1]["SI_type"][pattern][0])
                UMIs = sams[key1]["SI_type"][pattern][1]
                sams[key1]["allele"].append([SI_count, SI_type, UMIs])

        if sams[key1]["L_type"] != {}:
            for pattern in sams[key1]["L_type"]:
                L_count = int(sams[key1]["L_type"][pattern][0])
                UMIs = sams[key1]["L_type"][pattern][1]
                sams[key1]["allele"].append([L_count, pattern, UMIs])

        if sams[key1]["SNP_type"] != {}:
            for pattern in sams[key1]["SNP_type"]:
                SNP_count = int(sams[key1]["SNP_type"][pattern][0])
                UMIs = sams[key1]["SNP_type"][pattern][1]
                sams[key1]["allele"].append([SNP_count, pattern, UMIs])

    return sams

def rank_by_group(cells):

    #### TO BE UPDATED: Adding confidence?

    cells_to_remove = []
    for sc in cells:

        cells[sc]["genotype"] = ""

        # rank and store the alleles with each count
        alleles_and_counts = sorted(cells[sc]["allele"],reverse=True)
        cells[sc]["allele"] = alleles_and_counts

        # store the total number of the reads
        extra_alleles = 0
        for i in range(2,len(alleles_and_counts)):
            extra_alleles += alleles_and_counts[i][0]
        valid_alleles = alleles_and_counts[0][0] + alleles_and_counts[1][0]
        total_counts = extra_alleles + alleles_and_counts[0][0] + alleles_and_counts[1][0]
        cells[sc]["total_count"] = total_counts
        cells[sc]["total_valid_count"] = valid_alleles

        count_1st = alleles_and_counts[0][0]
        count_2nd = alleles_and_counts[1][0]

        # Remove blank cells
        if total_counts == 0:
            cells_to_remove.append(sc)
        # less than 10 will be considered as "NULL/NULL"
        elif valid_alleles <= 1:
            cells[sc]["genotype"] = "NULL/NULL"
        # mono/biallelic mark
        # elif count_2nd < 10 and count_2nd < 0.2 * count_1st:
        #     cells[sc]["genotype"] = "mono_" + alleles_and_counts[0][1]
        # mono/biallelic mark
        elif count_2nd < 0.05 * count_1st:
            cells[sc]["genotype"] = "mono_" + alleles_and_counts[0][1] 
        else:
            names = sorted([alleles_and_counts[0][1],alleles_and_counts[1][1]])
            cells[sc]["genotype"] = names[0] + "/" + names[1]
            for i in range(2,len(alleles_and_counts)):
                # Will consider to be dynamics in the future
                if alleles_and_counts[i][0] >= 0.1 * total_counts and alleles_and_counts[i][0] >= 0.3 * alleles_and_counts[1][0]:
                    cells[sc]["genotype"] = "doublet"   
                    break
                         
        if re.search("mono",cells[sc]["genotype"]):
            ##!! Set the allele with inferred types as "NULL", already stored the total_count before
            cells[sc]["allele"].insert(1,cells[sc]["allele"][0]) 
            cells[sc]["allele"][0][0] = "*"
            cells[sc]["allele"][1][0] = "*"

        if re.search("SI", cells[sc]["genotype"]) or re.search("L", cells[sc]["genotype"]):

            if re.search("mono", cells[sc]["genotype"]):
                cells[sc]["genotype_group"] = re.split(r'[\+\-]',cells[sc]["genotype"])[0]
            else:
                cells[sc]["genotype_group"] = re.split(r'[\+\-]',cells[sc]["genotype"].split("/")[0])[0] + "/" + re.split(r'[\+\-]',cells[sc]["genotype"].split("/")[1])[0]
        else:
            cells[sc]["genotype_group"] = cells[sc]["genotype"]

        ## SNP_138G>A -> SNP in the group, like SI_Out-1_137:138 -> SI_Out
        cells[sc]["genotype_group"] = re.sub(r"SNP_[^/]*", "SNP", cells[sc]["genotype_group"])


    for sc in cells_to_remove:
        del cells[sc]

    return cells

def clonal_genotype(cells, outputfile):

    alleles = {}
    total_count = 0 
    for cell in cells.keys():   
        if cells[cell]["allele"][0][1] not in alleles:
            alleles[cells[cell]["allele"][0][1]] = 1
        else:
            alleles[cells[cell]["allele"][0][1]] += 1

    total_count = len(cells)

    alleles_sorted = sorted(alleles.items(), key=lambda x:x[1], reverse=True)

    try:

        valid_count =  alleles_sorted[0][1] + alleles_sorted[1][1]

        f = open(outputfile,'w')
        clonal_ID = (outputfile.split("/")[-1]).split("extend")[0]
     
        f.write("Allele_1\tCount_1\tPercent_2\tAllele_2\tCount_2\tPercent_2\tTotal_valid_count\tTotal_count\tGenotype\tAlleles_all\tClone_ID\n")

        if alleles_sorted[1][1] > 0.05*valid_count:
            f.write("{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\n".format(alleles_sorted[0][0], alleles_sorted[0][1], round(alleles_sorted[0][1]/valid_count,2), \
                                                                        alleles_sorted[1][0], alleles_sorted[1][1], round(alleles_sorted[1][1]/valid_count,2), \
                                                                        valid_count, total_count,alleles_sorted[0][0] + "/" + alleles_sorted[1][0],alleles_sorted,clonal_ID))
        else:
            f.write("{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\n".format(alleles_sorted[0][0], "*",  "*", \
                                                                        alleles_sorted[0][0], "*",  "*", \
                                                                        valid_count, total_count, "mono_" + alleles_sorted[0][0], alleles_sorted,clonal_ID))       

        f.close()
    
    except:
        print(alleles_sorted)

def second_allele(cell):

    ## Monoallelic cells: allele[0] and [1] are the "*"-masked top allele, the real 2nd allele follows
    if len(cell["allele"]) < 3 or not cell["allele"][2][0]:
        return "NULL", 0
    return cell["allele"][2][1], cell["allele"][2][0]

def print_output(cells,barcodes,project_name, outputfile):

    f = open(outputfile,'w')

    f.write("Cell_BC\tAllele_1\tCount_1\tPercent_2\tAllele_2\tCount_2\tPercent_2\tTotal_valid_count\tTotal_count\tGenotype\tGenotype_group\n")
    genotypes = {}
    for barcode in barcodes:
        if barcode not in cells.keys():
            f.write("{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\n".format(project_name + barcode + "-1","NULL",0,"NULL",0,0,0,0,0,"NULL/NULL","NULL/NULL"))
        elif cells[barcode]["total_valid_count"] <= 1:  
            f.write("{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\n".format(project_name + barcode + "-1","NULL",0,"NULL",0,0,0,0,0,"NULL/NULL","NULL/NULL"))
        else:
            if cells[barcode]["genotype"] not in genotypes:
                genotypes[cells[barcode]["genotype"]] = 1
            else:
                genotypes[cells[barcode]["genotype"]] += 1

            if cells[barcode]["allele"][0][0] != "*":
                f.write("{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\n".format(project_name + barcode + "-1", \
                                                    cells[barcode]["allele"][0][1], cells[barcode]["allele"][0][0], \
                                                    round(cells[barcode]["allele"][0][0]/cells[barcode]["total_valid_count"],2),\
                                                    cells[barcode]["allele"][1][1], cells[barcode]["allele"][1][0], \
                                                    round(cells[barcode]["allele"][1][0]/cells[barcode]["total_valid_count"],2),\
                                                    cells[barcode]["total_valid_count"],cells[barcode]["total_count"],\
                                                    cells[barcode]["genotype"],cells[barcode]["genotype_group"]))
            else:
                # Monoallelic: same columns as biallelic, with the 2nd allele below the cutoff
                # and only Allele_1's reads in Total_valid_count
                allele_2, count_2 = second_allele(cells[barcode])
                count_1 = cells[barcode]["total_valid_count"] - count_2
                f.write("{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\n".format(project_name + barcode + "-1", \
                                                    cells[barcode]["allele"][0][1], count_1, \
                                                    round(count_1/cells[barcode]["total_valid_count"],2),\
                                                    allele_2, count_2, \
                                                    round(count_2/cells[barcode]["total_valid_count"],2),\
                                                    count_1,cells[barcode]["total_count"],\
                                                    cells[barcode]["genotype"],cells[barcode]["genotype_group"]))
    f.close()

def print_all_alleles(cells,barcodes,project_name,outputfile):

    f = open(outputfile,'w')

    f.write("Cell_BC\tGenotype_group\tAlleles_all\n")
    for barcode in barcodes:
        if barcode not in cells.keys():
            f.write("{}\t{}\t{}\n".format(project_name + barcode + "-1","NULL/NULL","NULL"))
            # to keep tracking all cells
        elif cells[barcode]["total_valid_count"] < 1:  
            f.write("{}\t{}\t{}\n".format(project_name + barcode + "-1","NULL/NULL","NULL"))
        else:             
            if cells[barcode]["allele"][0][0] != "*":
                f.write("{}\t{}\t{}\n".format(project_name + barcode + "-1", \
                                            cells[barcode]["genotype_group"], \
                                            cells[barcode]["allele"]))
            else:
                f.write("{}\t{}\t{}\n".format(project_name + barcode + "-1", \
                                            cells[barcode]["genotype_group"], \
                                            cells[barcode]["allele"][1:]))
    f.close()

def read_reference(filename):
    
    if filename is None:
        return None
    return str(next(SeqIO.parse(filename, "fasta")).seq).upper()

def representative_read(cell, label):
    
    reads = cell["allele_reads"].get(label)
    return reads.most_common(1)[0][0] if reads else None

def indel_outcome(seq, mstart, cigar, op_index, reference, flank=5):

    ops = [(int(length), op) for length, op in re.findall(r'(\d+)([A-Z])', cigar)]
    length, op = ops[op_index]
    seq_idx = sum(n for n, o in ops[:op_index] if o in "MIS=X")
    ref_idx = mstart - 1 + sum(n for n, o in ops[:op_index] if o in "MDN=X")

    if op == "I":
        indel = seq[seq_idx:seq_idx + length]
        downstream_idx = seq_idx + length
    else:
        indel = reference[ref_idx:ref_idx + length] if reference else "N" * length
        downstream_idx = seq_idx

    return "-".join([seq[max(seq_idx - flank, 0):seq_idx], indel, seq[downstream_idx:downstream_idx + flank]])

def allele_outcome(cell, label, pattern_pos, reference):

    from scGoT_edit_base_editing import _extract_target_region

    if not label:
        return ""
    read = representative_read(cell, label)
    if read is None:
        return "NA"

    seq, mstart, cigar, op_index = read
    if label.startswith("SI_"):
        return indel_outcome(seq, mstart, cigar, op_index, reference)
    if re.match(r"L[DI][+-]", label):
        return "----------"
    start, end = pattern_pos.split(":")
    return _extract_target_region(seq, mstart, cigar, int(start), int(end))

def called_alleles(cells, barcode):

    if barcode not in cells or cells[barcode]["total_valid_count"] <= 1:
        return None
    alleles = cells[barcode]["allele"]
    if alleles[0][0] == "*":
        return [alleles[0][1], ""]
    return [alleles[0][1], alleles[1][1]]

def add_outcome_columns(cells, barcodes, pattern_pos, reference, outputfile):

    with open(outputfile) as f:
        lines = f.read().splitlines()
    with open(outputfile, "w") as f:
        f.write(lines[0] + "\tOutcome_1\tOutcome_2\n")
        for barcode, line in zip(barcodes, lines[1:]):
            labels = called_alleles(cells, barcode)
            if labels is None:
                f.write("{}\tNA\tNA\n".format(line))
            else:
                if labels[1] == "":
                    # Monoallelic: Outcome_2 follows the Allele_2 that print_output shows
                    labels = [labels[0], second_allele(cells[barcode])[0]]
                outcomes = [allele_outcome(cells[barcode], label, pattern_pos, reference) for label in labels]
                f.write("{}\t{}\t{}\n".format(line, outcomes[0], outcomes[1]))

def print_genotyped_reads(cells, barcodes, project_name, outputfile):

    with open(outputfile, "w") as f:
        f.write("Cell_BC\tAllele_1\tAllele_2\tGenotype\tGenotype_group\tRead_1\tRead_2\n")
        for barcode in barcodes:
            cell_id = project_name + barcode + "-1"
            labels = called_alleles(cells, barcode)
            if labels is None:
                f.write("{}\tNULL\tNULL\tNULL/NULL\tNULL/NULL\tNA\tNA\n".format(cell_id))
                continue

            cell = cells[barcode]
            reads = []
            for label in labels:
                read = representative_read(cell, label)
                reads.append(read[0] if read else ("NA" if label else ""))
            f.write("{}\t{}\t{}\t{}\t{}\t{}\t{}\n".format(cell_id, labels[0], labels[1], \
                                                cell["genotype"], cell["genotype_group"], \
                                                reads[0], reads[1]))

def genotype_group_stats(cells):

    genotypes = {}

    for cell in cells:
        if cells[cell]["genotype_group"] not in genotypes:
            genotypes[cells[cell]["genotype_group"]] = 1
        else:
            genotypes[cells[cell]["genotype_group"]] += 1

    return genotypes

def run_class(sam, bc, project_name, types, cutsite, pattern_pos, reference=None):

    # reference: FASTA used for the alignment, for the deleted bases in Outcome_1/2 (N without one)
    # and the positions of the SNP alleles (reads not matching -t are dropped without one)
    cutsite = int(cutsite)
    reference = read_reference(reference)

    types_dict = {}
    for Type in types.split(','):
        types_dict[Type.split('_')[0]] = Type.split('_')[1]

    sams = read_sam(sam, types_dict)

    # Import the barcodes generated from filtered transcriptome to maintain the same list of cells
    BCs = read_csv(bc)

    ungenotyped_cells = classify_Unmod_LD_LI_and_SI(sams, cutsite, types_dict, pattern_pos, reference=reference)
    genotyped_cells = rank_by_group(ungenotyped_cells)

    output_filename = sam.replace("_aligned.sam", "_genotype.txt")
    output_alleles_filename = sam.replace("_aligned.sam", "_alleles.txt")
    output_reads_filename = sam.replace("_aligned.sam", "_genotyped_reads.txt")
    output_figurename = sam.replace("_aligned.sam", "_genotype_distribution.png")

    if BCs != None:
        print_output(genotyped_cells, BCs, project_name, output_filename) 
        add_outcome_columns(genotyped_cells, BCs, pattern_pos, reference, output_filename)
        print_genotyped_reads(genotyped_cells, BCs, project_name, output_reads_filename)
        print_all_alleles(genotyped_cells, BCs, project_name, output_alleles_filename)
    else:
        clonal_genotype(genotyped_cells, output_filename)

    # Visualize the distribution of genotype groups
    genotypes = genotype_group_stats(genotyped_cells)
    distribute_genotype_groups(genotypes, output_figurename)

if __name__ == "__main__":
    run_class(*sys.argv[1:])
