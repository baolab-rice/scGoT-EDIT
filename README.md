# Introduction
scGoT-EDIT combines targeted genotyping with single-cell transcriptomics and additionally analyzes base-editing outcomes. This platform quantifies the impact of genome editing and phenotypic outcomes at single-cell resolution.

# Environment Setup and Installation

***Downloads requirement***\
_Python_\
To get started, install Python from the [official Python website](https://www.python.org/downloads/). We recommend downloading ``Python version 3.12`` or any later version. Follow the on-screen prompts and complete installation.

_minimap2_\
Next, install minimap2 through Python binding, a package known as mappy. We used ``mappy version 2.31`` but any later version works as well. For quick and simple installation, we recommend having [Anaconda](https://www.anaconda.com/docs/getting-started/anaconda/install/overview) or [Miniconda](https://www.anaconda.com/docs/getting-started/miniconda/install/overview) previously installed. Then, run the following command into an existing and activated environment.\
```conda install mappy```

Alternatively, minimap2 can be installed using pip:
```pip install mappy```

Or by following the instructions [here](https://bioconda.github.io/recipes/mappy/README.html).

_VSEARCH_\
Then, install VSEARCH. We used ``VSEARCH version v2.27.0`` but any later version works as as well. We suggest installing the latest version such as v2.32.0, for processing efficiency purposes. This can be installed through conda using the following command:\
```conda install bioconda::vsearch```

Alternatively, VSEARCH can be installed by following the instructions [here](https://github.com/torognes/vsearch).

_trimmomatic_\
Afterward, install trimmomatic. We used ``trimmomatic version 0.40`` but any later version works as well. We suggest installing the latest version for processing efficiency purposes. This can be installed through conda using the following command:\
```conda install trimmomatic```

Alternatively, trimmomatic can be installed by following the instructions [here](https://bioconda.github.io/recipes/trimmomatic/README.html).

_Racon_\
Lastly, install Racon. We used ``Racon version 1.5.0`` but any later version works as well. We suggest installing the latest version for processing efficiency purposes. This can be installed through conda using the following command:\
```conda install racon```

Alternative methods for installing Racon can be found [here](https://github.com/lbcb-sci/racon).

***Packages requirement***\
After installing Python and minimap2, download the packages below. These are the versions we have used but it is not necessary to have the exact same versions.
- biopython (1.78)
- matplotlib (3.10.0)
- numpy (1.26.4)
- pandas (2.3.2)

# Quick Start
For ***CRISPR editing mode***, open Python and enter the following:

```python scGoT_EDIT_pipeline.py\ -r1 path/to/R1.fastq\ -r2 path/to/R2.fastq\ -bc path/to/barcodes.csv\ -g path/to/reference.fa\ -t type1_sequence1, type2_sequence2, ...\ -tp int:int\ -c int```

**-r1** is the Read 1 sequence file in .fastq format that contains both the cell barcadoe and UMI (28 bp).

**-r2** is the Read 2 sequence file in .fastq format that contains the transcript sequence (+50 bp). 

**-bc** is the cell barcode file that can either be in .csv or .txt format. 

**-g** is the reference file in .fa format of the expected PCR product of genotyping and must already be pre-indexed. 

**-t** is the unmodified region's name, sequence, and HDR that must be typed out in the following format: type1_sequence1, type2_sequence2, etc.

**-tp** is the position range of the modified regions, where _int_ is an integer value that must be entered. 

**-c** is the position of the cutsite in the reference, where _int_ is an integer value that must be entered.
\
\
\
For ***base editing mode***, open Python and enter the following:

```python scGoT_EDIT_pipeline.py\ -r1 path/to/R1.fastq\ -r2 path/to/R2.fastq\ -bc path/to/barcodes.csv\ -g path/to/reference.fa\ -t type1_sequence1, type2_sequence2, ...\ -be True\ -tp int:int\ -c int\ -on int```

**-r1**, **-r2**, **-bc**, **-g**, **-t**, **-tp**, and **-c** are the same arguments previously defined in ***CRISPR editing mode***.

**-be** activates the mode for base editing, which must be followed by _True_.

**-on** is the position of the on target site for base editing, where _int_ is an integer value that must be entered.

## Full List of Arguments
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
| -target | gRNA (string format) in the reference |
| -cg | Mode for clonal genotyping in .fastq format |
| -be | Mode for base editing outcomes quantification in .fastq format |
| -on | On target site for base editing |
| -becom | Combined base editing mode: label alleles by the combination of converted sites within modified regions position named with this prefix, e.g. 'G15' -> G15_C7, G15_C11, G15_C7C11... Also writes per-site conversion frequency (cell %%). Requires -bet and/or -on |
| -bet | Base editor for -becom: CBE (C>T) or ABE (A>G), e.g. '-bet CBE'. Add 'reverse' when the guide is on the opposite strand of the reference (e.g. '-bet CBE reverse'): reads are scored as G>A (CBE) / T>C (ABE) but still labeled C>T / A>G with sites numbered from the end of -tp |
| -lr | Using long reads as input (ONT/PacBio) in .fastq format |
| -s | SAM file for testing |
| -cs | Build one Read 2 Consensus for each Read 1 cluster instead of using only the centroid's Read 2 |
| -cm | Minimum reads for each Read 1 cluster to build a consensus (DEFAULT = 3) |
| -kh | Known homozygous cells for calibrating the contamination rate, one Cell_BC and/or Genotype label per line |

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
