# scGoT-edit
scGoT-edit is designed to access *HBB* edits and genotypically quantify high editing diversity of differentiated hematopoietic stem and progenitor cells (HSPCs) from sickle cell disease patients (SCD). The quantification is then linked to transcriptomes in single-cell RNA (scRNA).

Before genotype quantification, a barcode-based read consolidation module is implemented, which follows the standard 10x Genomics scRNA-seq, consisting of a 16-base pair (bp) single-cell barcode and a 12 bp unique molecular identifer (UMI).

## Determining ideal number of edits for downstream analysis
To determine the maximum number of edits that can be performed without compromising genetic information, we tested a low threshold of 2-3 edits and compared the results to a higher threshold of 1-2 edits using VSEARCH, a clustering tool. Running the command below will generate a file in .csv format containing a list of query and centroid identifiers for the desired threshold range.

```Unique Read IDs.py```
