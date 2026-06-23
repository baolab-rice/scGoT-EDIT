# Introduction
scGoT-EDIT combines targeted genotyping with single-cell transcriptomics and additionally analyzes base-editing outcomes. This platform quantifies the impact of genome editing and phenotypic outcomes at single-cell resolution.

# Environment Setup and Installation
To download the required packages using conda...

# Quick Start
| Argument | Description |
| --- | --- |
| -r1 | Read 1 sequence file including cell barcode and UMI (28 bp) in .fastq or .fastq.gz format |
| -r2 | Read 2 sequence file (transcript sequence usually at least 50 bp) in .fastq or .fastq.gz format |
| -ap | Optional adaptor file for Read 2 trimming in .fasta format |
| -bc | Cell barcode (usually from filtered transcriptome data for single cell analysis) in .csv format or .txt format |
| -g | Reference of expected PCR product of genotyping (pre-indexed) in .fasta format |
| -p | Seurat project name labeled in cell barcodes |
| -t | Unmodified region name, sequence, and HDR (or other modified regions) in the following format: type1_sequence1, type2_sequence2, ... |
| -tp | Position of modified regions (input either exact position or with tolerance of a few bp) |
| -c | Cutsite position in the reference |
| -cg | Mode for clonal genotyping in .fastq format |
| -be | Mode for base editing outcomes quantification in .fastq format |
| -on | On target site for base editing |
| -lr | Using long reads as input (ONT/PacBio) in .fastq format |
| -s | SAM file for testing |

## Determining ideal number of edits for read consolidation and alignment
To determine the maximum number of edits that can be performed without compromising genetic information, we tested a low threshold of 2-3 edits and compared the results to a higher threshold of 1-2 edits using VSEARCH, a clustering tool. Running the command below will generate a file in .csv format containing a list of query and centroid identifiers for the desired threshold range.

```Unique Read IDs.py```

Using the generated file containing a list of query and centroid identifiers, running the command below will display the alignment between sequences in read 1 and read 2.

```R1_R2_pairwise_code.py```

To further determine the total aligned sequences with gaps and those without gaps, running the commands below will calculate a raw count for the lower threshold of 2-3 edits and higher threshold of 1-2 edits, respectively.

```R2_0.88_0.9_show_gaps.py```

```R2_0.9_0.95_show_gaps```

## Filters for Allelic Genotypes Detection
To account for doublets, genotype counts are first sorted by abundance. Running the commands below will generate a genotyping matrix for mapping the genotypes to their phenotypes.
