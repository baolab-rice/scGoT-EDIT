# scGoT-edit
scGoT-edit is designed to access gene edits and genotypically quantify high editing diversity of differentiated hematopoietic stem and progenitor cells (HSPCs) from sickle cell disease patients (SCD). The quantification is then linked to transcriptomes in single-cell RNA (scRNA).

Before genotype quantification, a barcode-based read consolidation module is implemented, which follows the standard 10x Genomics scRNA-seq, consisting of a 16-base pair (bp) single-cell barcode and a 12 bp unique molecular identifer (UMI).

# Environment Setup and Installation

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
