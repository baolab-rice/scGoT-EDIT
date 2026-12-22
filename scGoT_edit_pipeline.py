import sys
import argparse
import pandas as pd

from scGoT_edit_reads_QC import run_QC
from scGoT_edit_UMI_consolidation import run_UMI_con
from scGoT_edit_read_consensus import run_consensus
from scGoT_edit_alignment import align_reads
from scGoT_edit_categorization import run_class
from scGoT_edit_base_editing import run_class_base_editing, run_class_base_editing_combined, run_conversion_frequency
from scGoT_edit_denoise import run_denoise_class
from scGoT_edit_visualization import plot_fraction_before_after
import scGoT_edit_cutsite

#### python3 scGoT_edit_pipeline.py bc.csv read1.fq read2.fq

def run_pipeline():

    # Run on clonal genotyping mode
    if args.clonal != False:
        print("[scGoT-edit Genotyping][Alignment generating..]")
        samfile = align_reads(args.clonal, args.reference)
        print("[scGoT-edit Genotyping][Alignment generation done.]")
        print("[scGoT-edit Genotyping][Genotyping...]")
        args.barcode = None
        run_class(samfile, args.barcode, args.project, args.types, args.cutsite, args.pattern_pos, reference=args.reference)
        print("[scGoT-edit Genotyping][Genotyping done.]")
    else:
        # Quality control
        ## parameters for reads QC
        ### The adaptor setting and pars for read2 could be changed based on needs
        if args.long_read != False:
            print("[scGoT-edit Genotyping][UMI consolidating for the reads...]")
            #clustered_reads = run_UMI_con_long(args.barcode, args.long_read)
            print("[scGoT-edit Genotyping][UMI consolidation done.]")
            exit()
        else:
            if args.sam == False:
                read1 = args.read1
                read2 = args.read2 
                adaptor = "ILLUMINACLIP:" + args.adaptor + "/:2:30:10"
                read1_pars = "CROP:28 MINLEN:28"
                #read1_pars = "CROP:28 MINLEN:28"
                #read2_pars = "MINLEN:50 PROTECTEDWINDOW:4:20:60"
                read2_pars = "CROP:300 MINLEN:50 PROTECTEDWINDOW:4:20:60"
                print("[scGoT-edit Genotyping][Reads trimming..]")
                read1_trimmed, read2_trimmed = run_QC(read1, read1_pars, read2, adaptor, read2_pars)
                print("[scGoT-edit Genotyping][Reads trimming done.]")

                # UMI consolidation 
                ## UMI consolidation is for read1 only
                print("[scGoT-edit Genotyping][UMI consolidating for read 1...]")
                clustered_reads, bc = run_UMI_con(args.barcode, read1_trimmed, read2_trimmed,
                                                uc=args.consensus, centroid_read2=not args.consensus)
                args.barcode = bc
                print("[scGoT-edit Genotyping][UMI consolidation done.]")

                # Read 2 consensus per read 1 (cell barcode + UMI) cluster
                if args.consensus:
                    print("[scGoT-edit Genotyping][Generating read 2 consensus (>= {} reads per cluster)...]".format(args.consensus_min_reads))
                    clustered_reads = run_consensus(args.barcode, read1_trimmed, read2_trimmed, min_reads=args.consensus_min_reads)
                    print("[scGoT-edit Genotyping][Read 2 consensus done.]")

                # Reads alignment
                print("[scGoT-edit Genotyping][Aligning reads...]")
                samfile = align_reads(clustered_reads, args.reference)
                print("[scGoT-edit Genotyping][Aligning reads done.]")
            else:
                samfile = args.sam

        # Allele type categorize
        be_tool = " ".join(args.base_editing_tool) if args.base_editing_tool else None
        if be_tool and not args.base_editing_combined:
            print("[scGoT-edit Genotyping][Note: -bet is only used with -becom; ignored.]")

        if args.base_editing_combined:
            print("[scGoT-edit Genotyping (Base Editing, combined)][Genotyping...]")
            run_class_base_editing_combined(samfile, args.barcode, args.project, args.types, args.cutsite, args.pattern_pos, args.base_editing_on_target, args.base_editing_combined,
                                            be_tool=be_tool, reference=args.reference)
            print("[scGoT-edit Genotyping (Base Editing, combined)][Genotyping done.]")

        elif args.base_editing == "True":
            pass
            print("[scGoT-edit Genotyping (Base Editing)][Genotyping...]")
            run_class_base_editing(samfile, args.barcode, args.project, args.types, args.cutsite, args.pattern_pos, args.base_editing_on_target, reference=args.reference)
            print("[scGoT-edit Genotyping (Base Editing)][Genotyping done.]")
        
        else:
            print("[scGoT-edit Genotyping][Genotyping...]")
            run_class(samfile, args.barcode, args.project, args.types, args.cutsite, args.pattern_pos, reference=args.reference)
            print("[scGoT-edit Genotyping][Genotyping done.]")

        if args.base_editing_combined:
            mode_suffix = "_BEcom"
        else:
            mode_suffix = "_BE" if args.base_editing == "True" else ""
        print("[scGoT-edit Genotyping][Denoising...]")
        run_denoise_class(samfile.replace("_aligned.sam", mode_suffix + "_alleles.txt"),
                          samfile.replace("_aligned.sam", mode_suffix + "_genotype.txt"),
                          known_homo_file=args.known_homo)
        print("[scGoT-edit Genotyping][Denoising done.]")

        if args.base_editing_combined:
            run_conversion_frequency(samfile.replace("_aligned.sam", "_BEcom_genotype_denoised.txt"),
                                     args.base_editing_combined, args.types, args.pattern_pos, args.base_editing_on_target,
                                     be_tool=be_tool)

        # Total_valid_count fraction distribution, before and after denoising
        print("[scGoT-edit Genotyping][Plotting fraction distributions...]")
        figures = plot_fraction_before_after(samfile.replace("_aligned.sam", mode_suffix + "_genotype.txt"),
                                             samfile.replace("_aligned.sam", mode_suffix + "_genotype_denoised.txt"))
        print("[scGoT-edit Genotyping][Fraction distributions done: {}]".format(", ".join(figures)))

def sampling_test(reads,reference,barcodes,types,cutsite,pattern_pos):
        # Reads alignment
        print("[scGoT-edit Genotyping][Aligning reads...]")
        samfile = align_reads(reads, reference)
        print("[scGoT-edit Genotyping][Aligning reads done.]")

        # Allele type categorize
        print("[scGoT-edit Genotyping][Genotyping...]")
        run_class(samfile, barcodes, "", types, cutsite, pattern_pos, reference=reference)
        print("[scGoT-edit Genotyping][Genotyping done.]")    


if __name__ == "__main__":

    desc = ""

    parser = argparse.ArgumentParser(description=desc) 

    ## Read files: Read1.fq.gz Read2.fq.gz 
    parser.add_argument('-r1','--read1',help="[Required] Read 1 sequence file, 28bp, including UMI and cell barcode, <.fastq or .fastq.gz>")
    parser.add_argument('-r2','--read2',help="[Required] Read 2 sequence file, transcript sequence, typically >= 50bp, <.fastq or .fastq.gz>")
    ## [optional] Adaptor file for read2 trimming. 
    parser.add_argument('-ap','--adaptor',default="",help="[Optional] Adaptor file for Read 2 trimming, <.fasta>")

    ## Cell barcodes for filtered cells
    parser.add_argument('-bc','--barcode',default="auto",required=False,help="[Required] Cell barcodes. Typically from filtered transcriptome data for single cell analysis. <.csv or .txt>")

    ## Reference of expected PCR product of genotyping
    parser.add_argument('-g','--reference',required=True,help="[Required] Reference of expected PCR product of genotyping. Pre-indexed .fasta")

    ## Name related inputs
    parser.add_argument('-p','--project',default="",help="[Optional] Seurat project name (orig.ident) labeled in cell barcodes.")

    # Options for categorization
    parser.add_argument('-t','--types',required=True,default="SCD_CCTGTGGAG,HBD_CCTGAGGAG,HDR_CCTGAAGAG",help="[Required] Umodefied region name and sequence and HDR or any other modified regions. \
        Format:type1_sequence1,type2_sequence2....")
    parser.add_argument('-tp','--pattern_pos',required=True,help="[Required] The position of the modified regions (exact postion or with a few bp tolerance).")
    parser.add_argument('-c','--cutsite',required=True,default="137",help="[Required] Cutsite position in reference.")

    # Option for finding cutsite position
    parser.add_argument('--target', required=False, type=str, help="gRNA (str) in reference.")

    # Clonal genotyping mode
    parser.add_argument('-cg','--clonal', default=False, help="Mode for clonal genotyping. .fastq")

    # Base editing mode 
    parser.add_argument('-be', '--base_editing', default=False, help="Mode for base editing outcomes quantification. .fastq")
    parser.add_argument('-on','--base_editing_on_target', default=False,help = "Base editing on-target site.")
    parser.add_argument('-becom', '--base_editing_combined', default="", help="[Optional] Combined base editing mode: label alleles by the combination of converted sites \
        within -tp, named with this prefix, e.g. 'G15' -> G15_C7, G15_C11, G15_C7C11... Also writes per-site conversion frequency (cell %%). Requires -bet and/or -on. (DEFAULT = off)")
    parser.add_argument('-bet', '--base_editing_tool', nargs='+', default=None, help="[Optional] Base editor for -becom: CBE (C>T) or ABE (A>G), e.g. '-bet CBE'. \
        Add 'reverse' when the guide is on the opposite strand of the reference ('-bet CBE reverse'): reads are scored as G>A (CBE) / T>C (ABE) but still labeled C>T / A>G, \
        with sites numbered from the end of -tp. (DEFAULT = inferred from the base at -on)")

    # Long-read mode
    parser.add_argument('-lr', '--long_read', default=False, help="Long reads as input (ONT/PacBio). <.fastq>")

    parser.add_argument('-s', '--sam', default=False, help="Could provide SAM file for testing")

    # Read 2 consensus from read 1 (cell barcode + UMI) clusters
    parser.add_argument('-cs', '--consensus', default=False, action='store_true', help="[Optional] Build one read 2 consensus per read 1 cluster instead of using only the centroid's read 2.")
    parser.add_argument('-cm', '--consensus_min_reads', type=int, default=3, help="[Optional] Minimum reads per read 1 cluster to build a consensus (DEFAULT = 3).")

    # Cross-cell contamination denoising
    parser.add_argument('-km', '--known_mono', default=None, help="[Optional] Known monoallelic cells for calibrating the contamination rate, one Cell_BC and/or Genotype label per line. \
        (DEFAULT = estimate from the valid/total read ratio in _genotype.txt)")
    
    # ## Verbal mode 
    # parser.add_argument('-v','--verbal',default=False,action='store_true',help="[Optional] Run pipeline in verbal mode.\
    #     (DEFAULT = False)")

    args = parser.parse_args()

    # Cutsite position detection
    pos = scGoT_edit_cutsite.run(args)
    print(f"Cleavage site: {pos}")

    run_pipeline()
