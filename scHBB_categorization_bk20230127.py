from pickle import TRUE
import sys
import re
from scHBB_sc_mapping import read_csv
from Bio import SeqIO

### Usage: python3 scHBB_class.py SAM scBC

def read_sam(filename):
    
    IDs = {}
    with open(filename,'r') as f:
        for line in f:
            newline = line.split('\t')
            if len(newline) > 7:
                ID = newline[0]
                cigar = newline[5]
                if cigar == "*":continue
                seq = newline[9]
                mstart = newline[3]  
                if ID not in IDs:
                    IDs[ID] = {"reads":[[mstart,cigar,seq]],"allele":[[0,"HDR"],[0,"SCD"],[0,"LD"],[0,"SI_In"],[0,"SI_Out"],[0,"LI"],[0,"HBD"]]}
                else:
                    IDs[ID]["reads"].append([mstart,cigar,seq])

    return IDs

def classify_HDR_and_SCD_from_Unmod(seq):
    seq_HDR = "CCTGAAGAG"
    seq_SCD = "CCTGTGGAG"
    seq_HBD = "CCTGAGGAG"

    if re.search(seq_HDR,seq):
        return "HDR"
    elif re.search(seq_SCD,seq):
        return "SCD"
    elif re.search(seq_HBD,seq):
        return "HBD"

def classify_Unmod_LD_LI_and_SI(sams,cutsite):

    def HDR_and_SCD(seq):
        flag = classify_HDR_and_SCD_from_Unmod(seq)
        if flag == "HDR":
            sams[key1]["allele"][0][0] += 1
        elif flag == "SCD":
            sams[key1]["allele"][1][0] += 1
        elif flag == "HBD":
            sams[key1]["allele"][6][0] += 1

    def In_and_Out(num):
        if num % 3 == 0:
            sams[key1]["allele"][3][0] += 1
        else:
            sams[key1]["allele"][4][0] += 1

    for key1,value in sams.items():
        sams[key1]["SI_type"] = {}
        for read in value["reads"]:    
            mstart = read[0]
            cigar = read[1]
            seq = read[2]

            ## Perfect matching cigar but some INDEL may happen beyond the cutsite
            if re.search('[NDI]',cigar) == None:
                HDR_and_SCD(seq)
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
                        if int(pos[0]) >= 50:
                            ## LD
                            sams[key1]["allele"][2][0] += 1
                            break
                        else:
                            # For now, treat small deletions and insertion same as SI
                            # Need more quantification between deletions and insertions
                            # Do we also need to check the position?
                            pattern = str(pos[0]) + pos[1]
                            if pattern not in sams[key1]["SI_type"]:
                                sams[key1]["SI_type"][pattern] = 1
                            else:
                                sams[key1]["SI_type"][pattern] += 1
                            In_and_Out(int(pos[0]))
                            break
                    ## Small deletion or insertion
                    ## We could also store the size of INDEL if needed
                    elif re.match('[DI]',pos[1]):
                        cutpos = int(mstart)
                        for j in range(i):
                            cutpos += int(poses[j][0])
                        ## INDEL around the cutsite
                        if cutsite - 5 <= cutpos <= cutsite + 5:
                            if re.match('[I]',pos[1]) and int(pos[0]) >= 50:
                                ## For LI, only detect that around the cut-site
                                sams[key1]["allele"][5][0] += 1
                            else:
                                pattern = str(pos[0]) + pos[1]
                                if pattern not in sams[key1]["SI_type"]:
                                    sams[key1]["SI_type"][pattern] = 1
                                else:
                                    sams[key1]["SI_type"][pattern] += 1
                                In_and_Out(int(pos[0]))
                            break
                    if i == len(poses) - 1:
                        classify_HDR_and_SCD_from_Unmod(seq) 

 
        sorted(sams[key1]["SI_type"],reverse=True)
    return sams

def rank_by_group(cells):

    #### TO BE UPDATED: Adding confidence?

    cells_to_remove = []
    for sc in cells:

        cells[sc]["genotype"] = ""
        SI_flag0 = False

        # rank and store the alleles with each count
        alleles_and_counts = sorted(cells[sc]["allele"],reverse=True)
        cells[sc]["allele"] = alleles_and_counts

        # store the total number of the reads
        extra_alleles = alleles_and_counts[2][0] + alleles_and_counts[3][0] + alleles_and_counts[4][0] + alleles_and_counts[5][0] + alleles_and_counts[6][0]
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

        ##?? If coutns of other types more than 5% of the count of total types, then considered as multilets
        if extra_alleles > 0.05 * total_counts:
            cells[sc]["genotype"] = "multi"
            SI_flag0 = True # Still need to check if multiple SIs
        ##?? If the second allele is less than 5% of the count of the fisrt one, then considered as the second one is misled
        else:
            count_1st = alleles_and_counts[0][0]
            count_2nd = alleles_and_counts[1][0]
            if count_2nd < 0.05 * count_1st:
                ## Fisrt deal with heter/homo SI
                if alleles_and_counts[0][1] in ["SI_In","SI_Out"]:
                    SI_flag0 = True              
                else:
                    ##?? For now, simply take a total of the counts
                    cells[sc]["genotype"] = "homo_" + alleles_and_counts[0][1]
            else:
                names = sorted([alleles_and_counts[0][1],alleles_and_counts[1][1]])
                cells[sc]["genotype"] = names[0] + "/" + names[1]
        
        if SI_flag0 == True: # The flag0 could from two resources

            if alleles_and_counts[0][1] in ["SI_In","SI_Out"]: # To specify it's from "multi" or 2 < 0.05 1
                SIs = cells[sc]["SI_type"]
                SIs_num = len(SIs)
                if SIs_num > 1:
                    SI_flag1 = ""
                    SI_flag2 = ""
                    SIs_sorted = sorted(SIs, key=SIs.get, reverse=True)
                    
                    if SIs_num > 2:
                        i = 1
                        extra_SIs = 0
                        while SIs_num - i > 1:
                            extra_SIs += cells[sc]["SI_type"][SIs_sorted[SIs_num - i]] 
                            i += 1
                        SIs_1st_and_2nd = cells[sc]["SI_type"][SIs_sorted[0]] + cells[sc]["SI_type"][SIs_sorted[1]]
                        SIs_count = SIs_1st_and_2nd + extra_SIs
                        if extra_SIs < 0.05 * SIs_count:
                            SI_flag1 = "equal2"                          
                        else:
                            cells[sc]["genotype"] = "multi"
                            SI_flag2 = "rename"                           
                    else:
                        SI_flag1 = "equal2"

                    if SI_flag1 == "equal2":
                        if cells[sc]["SI_type"][SIs_sorted[1]] < 0.05 * cells[sc]["SI_type"][SIs_sorted[0]] and cells[sc]["genotype"] != "multi":
                            cells[sc]["genotype"] = "homo_" + alleles_and_counts[0][1]  
                        else:
                            if cells[sc]["genotype"] != "multi":
                                cells[sc]["genotype"] = cells[sc]["allele"][0][1] + "/" + cells[sc]["allele"][0][1]
                            SI_flag2 = "rename"

                    if SI_flag2 == "rename":
                        cells[sc]["allele"].insert(1,cells[sc]["allele"][0]) 
                        cells[sc]["allele"][0][0] = cells[sc]["SI_type"][SIs_sorted[0]] 
                        cells[sc]["allele"][1][0] = cells[sc]["SI_type"][SIs_sorted[1]] 
                        cells[sc]["total_valid_count"] = cells[sc]["allele"][0][0] + cells[sc]["allele"][1][0]                    
                elif cells[sc]["genotype"] != "multi":
                    cells[sc]["genotype"] = "homo_" + alleles_and_counts[0][1]
                         
        if re.search("homo",cells[sc]["genotype"]):
            ##!! Set the allele with inferred types as "NULL", already stored the total_count before
            cells[sc]["allele"].insert(1,cells[sc]["allele"][0]) 
            cells[sc]["allele"][0][0] = "*"
            cells[sc]["allele"][1][0] = "*"
            
    
    for sc in cells_to_remove:
        del cells[sc]

    return cells

def print_output(cells,barcodes):

    print("Cell_BC\tAllele_1\tCount_1\tPercent_2\tAllele_2\tCount_2\tPercent_2\tTotal_valid_count\tTotal_count\tGenotype\tAlleles_all")
    genotypes = {}
    for barcode in barcodes:
        if barcode not in cells.keys():
            print("{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}".format("RNP_T3_" + barcode + "-1","NULL",0,"NULL",0,0,0,0,0,"NULL/NULL"))
        else:
            if cells[barcode]["genotype"] not in genotypes:
                genotypes[cells[barcode]["genotype"]] = 1
            else:
                genotypes[cells[barcode]["genotype"]] += 1

            if cells[barcode]["allele"][0][0] != "*":
                print("{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}".format("RNP_T3_" + barcode + "-1", \
                                                    cells[barcode]["allele"][0][1], cells[barcode]["allele"][0][0], \
                                                    round(cells[barcode]["allele"][0][0]/cells[barcode]["total_valid_count"],2),\
                                                    cells[barcode]["allele"][1][1], cells[barcode]["allele"][1][0], \
                                                    round(cells[barcode]["allele"][1][0]/cells[barcode]["total_valid_count"],2),\
                                                    cells[barcode]["total_valid_count"],cells[barcode]["total_count"],\
                                                    cells[barcode]["genotype"],cells[barcode]["allele"],cells[barcode]["SI_type"]))
            else:
                print("{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}".format("RNP_T3_" + barcode + "-1", \
                                                    cells[barcode]["allele"][0][1], cells[barcode]["allele"][0][0], \
                                                    "*",\
                                                    cells[barcode]["allele"][1][1], cells[barcode]["allele"][1][0], \
                                                    "*",\
                                                    cells[barcode]["total_valid_count"],cells[barcode]["total_count"],\
                                                    cells[barcode]["genotype"],cells[barcode]["allele"],cells[barcode]["SI_type"]))
    # for key in sorted(genotypes.keys()):
    #     print("{}\t{}".format(key,genotypes[key]))

def run_class(sam,bc):
    cutsite = 137
    sams = read_sam(sam)

    # Import the barcodes generated from filtered transcriptome to maintain the same list of cells
    # Is this very necessary?
    BCs = read_csv(bc)

    ungenotyped_cells = classify_Unmod_LD_LI_and_SI(sams,cutsite)
    genotyped_cells = rank_by_group(ungenotyped_cells)

    # print(genotyped_cells)

    print_output(genotyped_cells,BCs) 

if __name__ == "__main__":
    run_class(sys.argv[1],sys.argv[2])
