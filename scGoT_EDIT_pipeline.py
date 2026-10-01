import sys
import argparse
import pandas as pd

from scHBB_reads_QC import run_QC
from scHBB_UMI_consolidation import run_UMI_con
from scHBB_alignment import align_reads
from scHBB_categorization import run_class
from scHBB_base_editing import run_class_base_editing
import scGoT_edit_cutsite

#### python3 scHBB_pipeline.py bc.csv read1.fq read2.fq

def run_pipeline():

    # Run on clonal genotyping mode
    if args.clonal != False:
        print("[scHBB Genotyping][Alignment generating..]")
        samfile = align_reads(args.clonal, args.reference)
        print("[scHBB Genotyping][Alignment generation done.]")
        print("[scHBB Genotyping][Genotyping...]")
        args.barcode = None
        run_class(samfile, args.barcode, args.project, args.types, args.cutsite)
        print("[scHBB Genotyping][Genotyping done.]")
    else:
        # Quality control
        ## parameters for reads QC
        ### The adaptor setting and pars for read2 could be changed based on needs
        if args.long_read != False:
            print("[scHBB Genotyping][UMI consolidating for the reads...]")
            # clustered_reads = run_UMI_con_long(args.barcode, args.long_read)
            print("[scHBB Genotyping][UMI consolidation done.]")
            exit()
        else:
            read1 = args.read1
            read2 = args.read2 
            adaptor = "ILLUMINACLIP:" + args.adaptor + "/:2:30:10"
            read1_pars = "MINLEN:28 CROP:28"
            read2_pars = "SLIDINGWINDOW:4:20 MINLEN:50"
            print("[scHBB Genotyping][Reads trimming..]")
            read1_trimmed, read2_trimmed = run_QC(read1, read1_pars, read2, adaptor, read2_pars)
            print("[scHBB Genotyping][Reads trimming done.]")

             # UMI consolidation 
            ## UMI consolidation is for read1 only
            print("[scHBB Genotyping][UMI consolidating for read 1...]")
            clustered_reads = run_UMI_con(args.barcode, read1_trimmed, read2_trimmed)
            print("[scHBB Genotyping][UMI consolidation done.]")

        # Reads alignment
        print("[scHBB Genotyping][Aligning reads...]")
        # samfile = args.sam
        samfile = align_reads(clustered_reads, args.reference)
        print("[scHBB Genotyping][Aligning reads done.]")

        # Allele type categorize
        if args.base_editing == "True":
            pass
            print("[scHBB Genotyping (Base Editing)][Genotyping...]")
            run_class_base_editing(samfile, args.barcode, args.project, args.types, args.cutsite, args.pattern_pos, args.base_editing_on_target)
            print("[scHBB Genotyping (Base Editing)][Genotyping done.]")
        
        else:
            print("[scHBB Genotyping][Genotyping...]")
            run_class(samfile, args.barcode, args.project, args.types, args.cutsite, args.pattern_pos)
            print("[scHBB Genotyping][Genotyping done.]")

def sampling_test(reads,reference,barcodes,types,cutsite):
        # Reads alignment
        print("[scHBB Genotyping][Aligning reads...]")
        samfile = align_reads(reads, reference)
        print("[scHBB Genotyping][Aligning reads done.]")

        # Allele type categorize
        print("[scHBB Genotyping][Genotyping...]")
        run_class(samfile, barcodes, "", types, cutsite)
        print("[scHBB Genotyping][Genotyping done.]")    


if __name__ == "__main__":

    desc = ""

    parser = argparse.ArgumentParser(description=desc) 

    ## Read files: Read1.fq.gz Read2.fq.gz 
    parser.add_argument('-r1','--read1',help="[Required] Read 1 sequence file, 28bp, including UMI and cell barcode, <.fastq or .fastq.gz>")
    parser.add_argument('-r2','--read2',help="[Required] Read 2 sequence file, transcript sequence, typically >= 50bp, <.fastq or .fastq.gz>")
    ## [optional] Adaptor file for read2 trimming. 
    parser.add_argument('-ap','--adaptor',default="",help="[Optional] Adaptor file for Read 2 trimming, <.fasta>")

    ## Cell barcodes for filtered cells
    parser.add_argument('-bc','--barcode',required=True,help="[Required] Cell barcodes. Typically from filtered transcriptome data for single cell analysis. <.csv or .txt>")

    ## Reference of expected PCR product of genotyping
    parser.add_argument('-g','--reference',required=True,help="[Required] Reference of expected PCR product of genotyping. Pre-indexed .fasta")

    ## Name related inputs
    parser.add_argument('-p','--project',default="",help="[Optional] Seurat project name (orig.ident) labeled in cell barcodes.")

    # Options for categorization
    parser.add_argument('-t','--types',required=True,default="SCD_CCTGTGGAG,HBD_CCTGAGGAG,HDR_CCTGAAGAG",help="[Required] Unmodified region name and sequence and HDR or any other modified regions. \
        Format:type1_sequence1,type2_sequence2....")
    parser.add_argument('-tp','--pattern_pos',required=True,help="[Required] The position of the modified regions (exact position or with a few bp tolerance).")
    parser.add_argument('-c','--cutsite',required=True,default="137",help="[Required] Cutsite position in reference.")
    parser.add_argument('--target', required=False, type=str, help="gRNA (str) in reference.")

    # Clonal genotyping mode
    parser.add_argument('-cg','--clonal', default=False, help="Mode for clonal genotyping. .fastq")

    # Base editing mode 
    parser.add_argument('-be', '--base_editing', default=False, help="Mode for base editing outcomes quantification. .fastq")
    parser.add_argument('-on','--base_editing_on_target', default=False,help = "Base editing on-target site.")

    # Long-read mode
    parser.add_argument('-lr', '--long_read', default=False, help="Long reads as input (ONT/PacBio). <.fastq>")

    parser.add_argument('-s', '--sam', default=False, help="Could provide SAM file for testing")
    
    # ## Verbal mode 
    # parser.add_argument('-v','--verbal',default=False,action='store_true',help="[Optional] Run pipeline in verbal mode.\
    #     (DEFAULT = False)")

    args = parser.parse_args()
    pos = scGoT_edit_cutsite.run(args)
    print(f"Cleavage site: {pos}")


    run_pipeline()
