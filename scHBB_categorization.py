from pickle import TRUE
import sys
import re
from scHBB_sc_mapping import read_csv
from scHBB_visualization import distribute_genotype_groups
from Bio import SeqIO

### Usage: python3 scHBB_class.py SAM scBC
## Known bugs
## -pre-defined LD/LD -> 0 -> should be not in the figure

def read_sam(filename, types_dict):
    
    IDs = {}
    with open(filename,'r') as f:
        for line in f:
            newline = line.split('\t')
            if len(newline) > 7:
                # ID = newline[0]
                ID = newline[0].split("_")[0]
                UMI = newline[0].split("_")[1]
                cigar = newline[5]
                if cigar == "*":continue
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

def classify_Unmod_LD_LI_and_SI(sams, cutsite, types_dict, pattern_pos):

    pattern_pos_start = int(pattern_pos.split(":")[0])
    pattern_pos_end = int(pattern_pos.split(":")[1])

    flags = list(types_dict.keys())

    def HDR_and_SCD(seq):
        flag = classify_HDR_and_Unmod(seq, types_dict)
        try:
            index = flags.index(flag)
            # Will change the nested functions
            sams[key1]["allele"][index][0] += 1
            sams[key1]["allele"][index][2].append(UMI)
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
        N_types = {}

        for read in value["reads"]:    
            mstart = int(read[0])
            cigar = read[1]
            seq = read[2]
            UMI = read[3]

            ##! BUG need to be fixed: if sequence longer than reference 
            try:
                if pattern_pos_start - mstart -10 + int(cigar.split("S")[0]) < 0:
                    seq_start = 0
                else:
                    seq_start = pattern_pos_start - mstart -10 + int(cigar.split("S")[0])
                if pattern_pos_end - mstart + 11 + int(cigar.split("S")[0]) > len(seq):
                    seq_end = len(seq)
                else: 
                    seq_end = pattern_pos_end - mstart + 11 + int(cigar.split("S")[0])
                seq_pattern = seq[seq_start:seq_end] 
            except: seq_pattern = ""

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
                        cutpos_post = int(mstart)
                        for j in range(i+1):
                            if poses[j][1] != "S":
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
                        else:
                            pattern = "-" + str(pos[0]) + "_" + str(cutpos_pre) + ":" + str(cutpos_post)
                            if pattern not in sams[key1]["SI_type"]:
                                sams[key1]["SI_type"][pattern] = [1,[UMI]]
                            else:
                                sams[key1]["SI_type"][pattern][0] += 1
                                sams[key1]["SI_type"][pattern][1].append(UMI)
                        break
                    ## Small deletion or insertion
                    elif re.match('[DI]',pos[1]):
                        cutpos_post = int(mstart)
                        for j in range(i+1):
                            if poses[j][1] != "S":
                                cutpos_post += int(poses[j][0])
                        cutpos_pre = cutpos_post - int(poses[i][0])
                        ## INDEL around the cutsite
                        ############## 3rd need more considerations here
                        if cutpos_pre <= cutsite + 5 and cutpos_post >= cutsite - 5:
                            if re.match('[I]',pos[1]) and int(pos[0]) >= 50:
                                # sams[key1]["allele"][1][0] += 1
                                pattern = "LI" + "+" + str(pos[0]) + "_" + str(cutpos_pre) + ":" + str(cutpos_post)
                                if pattern not in sams[key1]["L_type"]:
                                    sams[key1]["L_type"][pattern] = [1,[UMI]]
                                else:
                                    sams[key1]["L_type"][pattern][0] += 1
                                    sams[key1]["L_type"][pattern][1].append(UMI)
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

        # Remove blank cells
        if total_counts == 0:
            cells_to_remove.append(sc)
         
        # After UMI consolidation, we consider total count = 1 as homo type
        if total_counts == 1:
            cells[sc]["genotype"] = "homo_" + alleles_and_counts[0][1]

        ##?? If coutns of other types more than 10% of the count of total types, then considered as multilets
        #if extra_alleles > 0.1 * total_counts:
        #    cells[sc]["genotype"] = "multi"
            # SI_flag0 = True # Still need to check if multiple SIs
        count_1st = alleles_and_counts[0][0]
        count_2nd = alleles_and_counts[1][0]
        # ADJUSTABLE 231110
        if count_2nd < 0.1 * count_1st:
            cells[sc]["genotype"] = "homo_" + alleles_and_counts[0][1]
        else:
            names = sorted([alleles_and_counts[0][1],alleles_and_counts[1][1]])
            cells[sc]["genotype"] = names[0] + "/" + names[1]
            for i in range(2,len(alleles_and_counts)):
                # Will consider to be dynamics in the future
                if alleles_and_counts[i][0] >= 0.8 * alleles_and_counts[1][0]:
                    cells[sc]["genotype"] = "multi" 
                    if valid_alleles < 10:
                        cells[sc]["genotype"] = "NULL/NULL"     
                    break
                         
        if re.search("homo",cells[sc]["genotype"]):
            ##!! Set the allele with inferred types as "NULL", already stored the total_count before
            cells[sc]["allele"].insert(1,cells[sc]["allele"][0]) 
            cells[sc]["allele"][0][0] = "*"
            cells[sc]["allele"][1][0] = "*"

        if re.search("SI", cells[sc]["genotype"]) or re.search("L", cells[sc]["genotype"]):

            if re.search("homo", cells[sc]["genotype"]):
                cells[sc]["genotype_group"] = re.split(r'[\+\-]',cells[sc]["genotype"])[0]
            else:
                cells[sc]["genotype_group"] = re.split(r'[\+\-]',cells[sc]["genotype"].split("/")[0])[0] + "/" + re.split(r'[\+\-]',cells[sc]["genotype"].split("/")[1])[0]
        else:
            cells[sc]["genotype_group"] = cells[sc]["genotype"]
            
    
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
                                                                        valid_count, total_count, "homo_" + alleles_sorted[0][0], alleles_sorted,clonal_ID))       

        f.close()
    
    except:
        print(alleles_sorted)


def print_output(cells,barcodes,project_name, outputfile):

    f = open(outputfile,'w')

    f.write("Cell_BC\tAllele_1\tCount_1\tPercent_2\tAllele_2\tCount_2\tPercent_2\tTotal_valid_count\tTotal_count\tGenotype\tGenotype_group\n")
    genotypes = {}
    for barcode in barcodes:
        if barcode not in cells.keys():
            f.write("{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\n".format(project_name + barcode + "-1","NULL",0,"NULL",0,0,0,0,0,"NULL/NULL","NULL/NULL"))
        elif cells[barcode]["total_valid_count"] < 10:  
            f.write("{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\n".format(project_name + barcode + "-1","NULL",0,"NULL",0,0,0,0,0,"Too_few_reads","NULL/NULL"))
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
                f.write("{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\n".format(project_name + barcode + "-1", \
                                                    cells[barcode]["allele"][0][1], cells[barcode]["allele"][0][0], \
                                                    "*",\
                                                    cells[barcode]["allele"][1][1], cells[barcode]["allele"][1][0], \
                                                    "*",\
                                                    cells[barcode]["total_valid_count"],cells[barcode]["total_count"],\
                                                    cells[barcode]["genotype"],cells[barcode]["genotype_group"]))
    f.close()


def print_all_alleles(cells,barcodes,project_name,outputfile):

    f = open(outputfile,'w')

    f.write("Cell_BC\tGenotype_group\tAlleles_all\n")
    for barcode in barcodes:
        if barcode not in cells.keys():
            f.write("{}\t{}\t{}\n".format(project_name + barcode + "-1","NULL","NULL"))
            # to keep tracking all cells
        elif cells[barcode]["total_valid_count"] < 1:  
            f.write("{}\t{}\t{}\n".format(project_name + barcode + "-1","NULL","NULL"))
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


def genotype_group_stats(cells):

    genotypes = {}

    for cell in cells:
        if cells[cell]["genotype_group"] not in genotypes:
            genotypes[cells[cell]["genotype_group"]] = 1
        else:
            genotypes[cells[cell]["genotype_group"]] += 1

    return genotypes


def run_class(sam, bc, project_name, types, cutsite, pattern_pos):

    cutsite = int(cutsite)

    types_dict = {}
    for Type in types.split(','):
        types_dict[Type.split('_')[0]] = Type.split('_')[1]

    sams = read_sam(sam, types_dict)

    # Import the barcodes generated from filtered transcriptome to maintain the same list of cells
    # Is this very necessary?
    BCs = read_csv(bc)

    ungenotyped_cells = classify_Unmod_LD_LI_and_SI(sams, cutsite, types_dict, pattern_pos)
    genotyped_cells = rank_by_group(ungenotyped_cells)

    output_filename = sam.replace("_aligned.sam", "_genotype.txt")
    output_alleles_filename = sam.replace("_aligned.sam", "_alleles.txt")
    output_figurename = sam.replace("_aligned.sam", "_genotype_distribution.png")

    if BCs != None:
        print_output(genotyped_cells, BCs, project_name, output_filename) 
        print_all_alleles(genotyped_cells, BCs, project_name, output_alleles_filename)
    else:
        clonal_genotype(genotyped_cells, output_filename)

    # Visualize the distribution of genotype groups
    genotypes = genotype_group_stats(genotyped_cells)
    distribute_genotype_groups(genotypes, output_figurename)


if __name__ == "__main__":
    run_class(sys.argv[1],sys.argv[2],sys.argv[3])
