#### Need to fix in genotyping

- Multilets recheck
  - ACAGGGACATTGACTG 
- HDR/SCD
  - ACAGGGACACGAGAAC

- CCTCAGTAGATGCAGC 
  - SI_Out, SI_Out -> SI_out/LD

python3 scHBB_class.py /Users/mingmingcao/Desktop/scRNAseq/scHBB/larger/scHBB/Alleles/scHBB_Genotyping.sam /Users/mingmingcao/Desktop/scRNAseq/scHBB/larger/scHBB/scHBB_bc_with_allele_all2.txt   > /Users/mingmingcao/Desktop/scRNAseq/scHBB/larger/scHBB/Alleles/test42.txt

!!!!! FOR NOW, USING MINISEQ DATA ONLY

#### Cut read1 [optional]

```shell
cutadapt --length 28
```

#### Extract BCs from read1

```shell
python3 scHBB_extract_BC.py <BARCODES> <FASTQ> > <BC>
```





#### Quality Control

```shell
# For read1
/Users/mingmingcao/opt/anaconda3/bin/trimmomatic SE -threads 4 \
/Users/mingmingcao/Desktop/scRNAseq/scHBB/data/genotyping/RAW_reads/scHBB_S1_L001_R1_001.fastq \
/Users/mingmingcao/Desktop/scRNAseq/scHBB/data/genotyping/Trimmed_reads/scHBB_S1_L001_R1_001_1.trimmed.fastq \
MINLEN:28
#### Input Reads: 516820 Surviving: 365734 (70.77%) Dropped: 151086 (29.23%)

# For read2
## Quality control and adaptor trimming
/Users/mingmingcao/opt/anaconda3/bin/trimmomatic SE -threads 4 \
/Users/mingmingcao/Desktop/scRNAseq/scHBB/data/genotyping/RAW_reads/scHBB_S1_L001_R2_001.fastq \
/Users/mingmingcao/Desktop/scRNAseq/scHBB/data/genotyping/Trimmed_reads/scHBB_S1_L001_R2_001_1_.trimmed.fastq \
ILLUMINACLIP:/Users/mingmingcao/Desktop/scRNAseq/scHBB/data/genotyping/Adaptors/scHBB_adapters.fa/:2:30:10 \
SLIDINGWINDOW:4:20 \
MINLEN:50

### No difference w/ or w/o adaptor trimming
#### w/ adaptor trimming 
Input Reads: 516820 Surviving: 314740 (60.90%) Dropped: 202080 (39.10%)
#### w/o adaptor trimming
Input Reads: 516820 Surviving: 314740 (60.90%) Dropped: 202080 (39.10%)
```

#### UMI Consolidation

```shell
# PATH to vsearch: /Users/mingmingcao/Desktop/Programs/vsearch/vsearch-2.22.1-macos-aarch64/bin/vsearch

## Extract UMIs in read_1 
awk '{
if (NR%4==1) print;
if (NR%4==2) print substr($0,17);
if (NR%4==3) print;
if (NR%4==0) print substr($0,17);
}' /Users/mingmingcao/Desktop/scRNAseq/scHBB/data/genotyping/Trimmed_reads/scHBB_S1_L001_R1_001_1.trimmed.fastq > /Users/mingmingcao/Desktop/scRNAseq/scHBB/data/genotyping/Processing_data/scHBB_S1_L001_R1_001_1_UMI.fastq

## Clustering UMIs
/Users/mingmingcao/Desktop/Programs/vsearch/vsearch-2.22.1-macos-aarch64/bin/vsearch --cluster_size \
/Users/mingmingcao/Desktop/scRNAseq/scHBB/data/genotyping/Processing_data/scHBB_S1_L001_R1_001_1_UMI.fastq \
--id 0.8 --centroids \
/Users/mingmingcao/Desktop/scRNAseq/scHBB/data/genotyping/Processing_data/scHBB_S1_L001_R1_001_1_UMI_centroids.fasta \
--minseqlength 12

#### Clusters: 341467 Size min 1, max 398, avg 1.1
#### Singletons: 319150, 87.3% of seqs, 93.5% of clusters

awk '{
if (NR%2==1) print substr($0,2);
}' /Users/mingmingcao/Desktop/scRNAseq/scHBB/data/genotyping/Processing_data/scHBB_S1_L001_R1_001_1_UMI_centroids.fasta > /Users/mingmingcao/Desktop/scRNAseq/scHBB/data/genotyping/Processing_data/scHBB_S1_L001_R1_001_1_UMI_centroids_IDs.txt
```

#### Sequence Alignment

```shell
# PATH to minimap2: /Users/mingmingcao/Desktop/Programs/minimap2/minimap2/minimap2


/Users/mingmingcao/Desktop/Programs/minimap2/minimap2/minimap2 -ax splice \
/Users/mingmingcao/Desktop/scRNAseq/scHBB/data/reference/HBB_sc_cDNA_final.fa \
/Users/mingmingcao/Desktop/scRNAseq/scHBB/data/genotyping/Processing_data/scHBB.fasta \
> /Users/mingmingcao/Desktop/scRNAseq/scHBB/data/genotyping/Processing_data/scHBB.sam
```

#### Quantification

```shell
grep "multi" /Users/mingmingcao/Desktop/scRNAseq/scHBB/data/genotyping/Final_outputs/20221116_scHBB_alleles.txt | wc -l

# Doublets/total = 181/1342
```

#### Doublets detection from single cell transcriptome

```R
remotes::install_github('chris-mcginnis-ucsf/DoubletFinder')
suppressMessages(require(DoubletFinder))

data.filt = FindVariableFeatures(data.filt, verbose = F)
data.filt = ScaleData(data.filt, vars.to.regress = c("nFeature_RNA", "percent_mito"),
    verbose = F)
data.filt = RunPCA(data.filt, verbose = F, npcs = 20)
data.filt = RunUMAP(data.filt, dims = 1:10, verbose = F)

# Can run parameter optimization with paramSweep, but skip for now.

# sweep.res <- paramSweep_v3(data.filt) sweep.stats <-
# summarizeSweep(sweep.res, GT = FALSE) bcmvn <- find.pK(sweep.stats)
# barplot(bcmvn$BCmetric, names.arg = bcmvn$pK, las=2)

# define the expected number of doublet cellscells.
nExp <- round(ncol(data.filt) * 0.04)  # expect 4% doublets
data.filt <- doubletFinder_v3(data.filt, pN = 0.25, pK = 0.09, nExp = nExp, PCs = 1:10)

# name of the DF prediction can change, so extract the correct column name.
DF.name = colnames(data.filt@meta.data)[grepl("DF.classification", colnames(data.filt@meta.data))]



cowplot::plot_grid(ncol = 2, DimPlot(data.filt, group.by = "orig.ident") + NoAxes(),
    DimPlot(data.filt, group.by = DF.name) + NoAxes())

data.filt = data.filt[, data.filt@meta.data[, DF.name] == "Singlet"]
dim(data.filt)

### 53 doublets detected from expectation 0.04, 172 doublets detected from expectation 0.13
### cell barcodes 26 from 172 vs 181 and 8 from 53 vs 181
### 46 from 53 vs 172

## NEXT: Check with other doublets detection tools and deep analysis on "multi" from genotyping.
```

 ##### NOTE20230111

```shell
python3 scHBB_extract_BC.py '/Users/mingmingcao/Desktop/scRNAseq/scHBB/data/reference/3M-february-2018.txt' '/Users/mingmingcao/Desktop/scRNAseq/scHBB/scHBB/7_samples/scHBB-UT-T1_S3_L001_R1_001_cut.fastq' > '/Users/mingmingcao/Desktop/scRNAseq/scHBB/scHBB/7_samples/UMIs/scHBB_UT_T1_UMI.fa';

python3 scHBB_extract_BC.py '/Users/mingmingcao/Desktop/scRNAseq/scHBB/data/reference/3M-february-2018.txt' '/Users/mingmingcao/Desktop/scRNAseq/scHBB/scHBB/7_samples/scHBB-RD-T1_S2_L001_R1_001_cut.fastq' > '/Users/mingmingcao/Desktop/scRNAseq/scHBB/scHBB/7_samples/UMIs/scHBB_RD_T1_UMI.fa';

python3 scHBB_extract_BC.py '/Users/mingmingcao/Desktop/scRNAseq/scHBB/data/reference/3M-february-2018.txt' '/Users/mingmingcao/Desktop/scRNAseq/scHBB/scHBB/7_samples/scHBB-RD-T3_S6_L001_R1_001_cut.fastq' > '/Users/mingmingcao/Desktop/scRNAseq/scHBB/scHBB/7_samples/UMIs/scHBB_RD_T3_UMI.fa';

python3 scHBB_extract_BC.py '/Users/mingmingcao/Desktop/scRNAseq/scHBB/data/reference/3M-february-2018.txt' '/Users/mingmingcao/Desktop/scRNAseq/scHBB/scHBB/7_samples/scHBB-RNP-T1_S1_L001_R1_001_cut.fastq' > '/Users/mingmingcao/Desktop/scRNAseq/scHBB/scHBB/7_samples/UMIs/scHBB_RNP_T1_UMI.fa';

python3 scHBB_extract_BC.py '/Users/mingmingcao/Desktop/scRNAseq/scHBB/data/reference/3M-february-2018.txt' '/Users/mingmingcao/Desktop/scRNAseq/scHBB/scHBB/7_samples/scHBB-RNP-T2_S4_L001_R1_001_cut.fastq' > '/Users/mingmingcao/Desktop/scRNAseq/scHBB/scHBB/7_samples/UMIs/scHBB_RNP_T2_UMI.fa';

python3 scHBB_extract_BC.py '/Users/mingmingcao/Desktop/scRNAseq/scHBB/data/reference/3M-february-2018.txt' '/Users/mingmingcao/Desktop/scRNAseq/scHBB/scHBB/7_samples/scHBB-RNP-T3_S5_L001_R1_001_cut.fastq' > '/Users/mingmingcao/Desktop/scRNAseq/scHBB/scHBB/7_samples/UMIs/scHBB_RNP_T3_UMI.fa';

python3 scHBB_extract_BC.py '/Users/mingmingcao/Desktop/scRNAseq/scHBB/data/reference/3M-february-2018.txt' '/Users/mingmingcao/Desktop/scRNAseq/scHBB/scHBB/7_samples/scHBB-UT-T3_S7_L001_R1_001_cut.fastq' > '/Users/mingmingcao/Desktop/scRNAseq/scHBB/scHBB/7_samples/UMIs/scHBB_UT_T3_UMI.fa'


/Users/mingmingcao/opt/anaconda3/bin/trimmomatic SE -threads 4 \
/Users/mingmingcao/Desktop/scRNAseq/scHBB/scHBB/7_samples/scHBB-UT-T3_S7_L001_R2_001.fastq \
/Users/mingmingcao/Desktop/scRNAseq/scHBB/scHBB/7_samples/scHBB-UT-T3_S7_L001_R2_001_trimmed.fastq \
ILLUMINACLIP:/Users/mingmingcao/Desktop/scRNAseq/scHBB/data/genotyping/Adaptors/scHBB_adapters.fa/:2:30:10 \
SLIDINGWINDOW:4:20 \
MINLEN:100;

/Users/mingmingcao/opt/anaconda3/bin/trimmomatic SE -threads 4 \
/Users/mingmingcao/Desktop/scRNAseq/scHBB/scHBB/7_samples/scHBB-RD-T1_S2_L001_R2_001.fastq \
/Users/mingmingcao/Desktop/scRNAseq/scHBB/scHBB/7_samples/scHBB-RD-T1_S2_L001_R2_001_trimmed.fastq \
ILLUMINACLIP:/Users/mingmingcao/Desktop/scRNAseq/scHBB/data/genotyping/Adaptors/scHBB_adapters.fa/:2:30:10 \
SLIDINGWINDOW:4:20 \
MINLEN:100;

/Users/mingmingcao/opt/anaconda3/bin/trimmomatic SE -threads 4 \
/Users/mingmingcao/Desktop/scRNAseq/scHBB/scHBB/7_samples/scHBB-RD-T3_S6_L001_R2_001.fastq \
/Users/mingmingcao/Desktop/scRNAseq/scHBB/scHBB/7_samples/scHBB-RD-T3_S6_L001_R2_001_trimmed.fastq \
ILLUMINACLIP:/Users/mingmingcao/Desktop/scRNAseq/scHBB/data/genotyping/Adaptors/scHBB_adapters.fa/:2:30:10 \
SLIDINGWINDOW:4:20 \
MINLEN:100;

/Users/mingmingcao/opt/anaconda3/bin/trimmomatic SE -threads 4 \
/Users/mingmingcao/Desktop/scRNAseq/scHBB/scHBB/7_samples/scHBB-RNP-T1_S1_L001_R2_001.fastq \
/Users/mingmingcao/Desktop/scRNAseq/scHBB/scHBB/7_samples/scHBB-RNP-T1_S1_L001_R2_001_trimmed.fastq \
ILLUMINACLIP:/Users/mingmingcao/Desktop/scRNAseq/scHBB/data/genotyping/Adaptors/scHBB_adapters.fa/:2:30:10 \
SLIDINGWINDOW:4:20 \
MINLEN:100;

/Users/mingmingcao/opt/anaconda3/bin/trimmomatic SE -threads 4 \
/Users/mingmingcao/Desktop/scRNAseq/scHBB/scHBB/7_samples/scHBB-RNP-T2_S4_L001_R2_001.fastq \
/Users/mingmingcao/Desktop/scRNAseq/scHBB/scHBB/7_samples/scHBB-RNP-T2_S4_L001_R2_001_trimmed.fastq \
ILLUMINACLIP:/Users/mingmingcao/Desktop/scRNAseq/scHBB/data/genotyping/Adaptors/scHBB_adapters.fa/:2:30:10 \
SLIDINGWINDOW:4:20 \
MINLEN:100;

/Users/mingmingcao/opt/anaconda3/bin/trimmomatic SE -threads 4 \
/Users/mingmingcao/Desktop/scRNAseq/scHBB/scHBB/7_samples/scHBB-RNP-T3_S5_L001_R2_001.fastq \
/Users/mingmingcao/Desktop/scRNAseq/scHBB/scHBB/7_samples/scHBB-RNP-T3_S5_L001_R2_001_trimmed.fastq \
ILLUMINACLIP:/Users/mingmingcao/Desktop/scRNAseq/scHBB/data/genotyping/Adaptors/scHBB_adapters.fa/:2:30:10 \
SLIDINGWINDOW:4:20 \
MINLEN:100;

/Users/mingmingcao/opt/anaconda3/bin/trimmomatic SE -threads 4 \
/Users/mingmingcao/Desktop/scRNAseq/scHBB/scHBB/7_samples/scHBB-UT-T1_S3_L001_R2_001.fastq \
/Users/mingmingcao/Desktop/scRNAseq/scHBB/scHBB/7_samples/scHBB-UT-T1_S3_L001_R2_001_trimmed.fastq \
ILLUMINACLIP:/Users/mingmingcao/Desktop/scRNAseq/scHBB/data/genotyping/Adaptors/scHBB_adapters.fa/:2:30:10 \
SLIDINGWINDOW:4:20 \
MINLEN:100

"""
TrimmomaticSE: Started with arguments:
 -threads 4 /Users/mingmingcao/Desktop/scRNAseq/scHBB/scHBB/7_samples/scHBB-UT-T3_S7_L001_R2_001.fastq /Users/mingmingcao/Desktop/scRNAseq/scHBB/scHBB/7_samples/scHBB-UT-T3_S7_L001_R2_001_trimmed.fastq ILLUMINACLIP:/Users/mingmingcao/Desktop/scRNAseq/scHBB/data/genotyping/Adaptors/scHBB_adapters.fa/:2:30:10 SLIDINGWINDOW:4:20 MINLEN:100
Using Long Clipping Sequence: 'AGATCGGAAGAGCGTCGTGTAGGGAAAGAGTGT'
Using Long Clipping Sequence: 'GCGATCTAGTGTAGATCTCGGTGGTCGCCGTATCATT'
ILLUMINACLIP: Using 0 prefix pairs, 1 forward/reverse sequences, 0 forward only sequences, 1 reverse only sequences
Quality encoding detected as phred33
Input Reads: 168948 Surviving: 107816 (63.82%) Dropped: 61132 (36.18%)
TrimmomaticSE: Completed successfully
TrimmomaticSE: Started with arguments:
 -threads 4 /Users/mingmingcao/Desktop/scRNAseq/scHBB/scHBB/7_samples/scHBB-RD-T1_S2_L001_R2_001.fastq /Users/mingmingcao/Desktop/scRNAseq/scHBB/scHBB/7_samples/scHBB-RD-T1_S2_L001_R2_001_trimmed.fastq ILLUMINACLIP:/Users/mingmingcao/Desktop/scRNAseq/scHBB/data/genotyping/Adaptors/scHBB_adapters.fa/:2:30:10 SLIDINGWINDOW:4:20 MINLEN:100
Using Long Clipping Sequence: 'AGATCGGAAGAGCGTCGTGTAGGGAAAGAGTGT'
Using Long Clipping Sequence: 'GCGATCTAGTGTAGATCTCGGTGGTCGCCGTATCATT'
ILLUMINACLIP: Using 0 prefix pairs, 1 forward/reverse sequences, 0 forward only sequences, 1 reverse only sequences
Quality encoding detected as phred33
Input Reads: 121045 Surviving: 71000 (58.66%) Dropped: 50045 (41.34%)
TrimmomaticSE: Completed successfully
TrimmomaticSE: Started with arguments:
 -threads 4 /Users/mingmingcao/Desktop/scRNAseq/scHBB/scHBB/7_samples/scHBB-RD-T3_S6_L001_R2_001.fastq /Users/mingmingcao/Desktop/scRNAseq/scHBB/scHBB/7_samples/scHBB-RD-T3_S6_L001_R2_001_trimmed.fastq ILLUMINACLIP:/Users/mingmingcao/Desktop/scRNAseq/scHBB/data/genotyping/Adaptors/scHBB_adapters.fa/:2:30:10 SLIDINGWINDOW:4:20 MINLEN:100
Using Long Clipping Sequence: 'AGATCGGAAGAGCGTCGTGTAGGGAAAGAGTGT'
Using Long Clipping Sequence: 'GCGATCTAGTGTAGATCTCGGTGGTCGCCGTATCATT'
ILLUMINACLIP: Using 0 prefix pairs, 1 forward/reverse sequences, 0 forward only sequences, 1 reverse only sequences
Quality encoding detected as phred33
Input Reads: 142998 Surviving: 84938 (59.40%) Dropped: 58060 (40.60%)
TrimmomaticSE: Completed successfully
TrimmomaticSE: Started with arguments:
 -threads 4 /Users/mingmingcao/Desktop/scRNAseq/scHBB/scHBB/7_samples/scHBB-RNP-T1_S1_L001_R2_001.fastq /Users/mingmingcao/Desktop/scRNAseq/scHBB/scHBB/7_samples/scHBB-RNP-T1_S1_L001_R2_001_trimmed.fastq ILLUMINACLIP:/Users/mingmingcao/Desktop/scRNAseq/scHBB/data/genotyping/Adaptors/scHBB_adapters.fa/:2:30:10 SLIDINGWINDOW:4:20 MINLEN:100
Using Long Clipping Sequence: 'AGATCGGAAGAGCGTCGTGTAGGGAAAGAGTGT'
Using Long Clipping Sequence: 'GCGATCTAGTGTAGATCTCGGTGGTCGCCGTATCATT'
ILLUMINACLIP: Using 0 prefix pairs, 1 forward/reverse sequences, 0 forward only sequences, 1 reverse only sequences
Quality encoding detected as phred33
Input Reads: 180612 Surviving: 102304 (56.64%) Dropped: 78308 (43.36%)
TrimmomaticSE: Completed successfully
TrimmomaticSE: Started with arguments:
 -threads 4 /Users/mingmingcao/Desktop/scRNAseq/scHBB/scHBB/7_samples/scHBB-RNP-T2_S4_L001_R2_001.fastq /Users/mingmingcao/Desktop/scRNAseq/scHBB/scHBB/7_samples/scHBB-RNP-T2_S4_L001_R2_001_trimmed.fastq ILLUMINACLIP:/Users/mingmingcao/Desktop/scRNAseq/scHBB/data/genotyping/Adaptors/scHBB_adapters.fa/:2:30:10 SLIDINGWINDOW:4:20 MINLEN:100
Using Long Clipping Sequence: 'AGATCGGAAGAGCGTCGTGTAGGGAAAGAGTGT'
Using Long Clipping Sequence: 'GCGATCTAGTGTAGATCTCGGTGGTCGCCGTATCATT'
ILLUMINACLIP: Using 0 prefix pairs, 1 forward/reverse sequences, 0 forward only sequences, 1 reverse only sequences
Quality encoding detected as phred33
Input Reads: 199899 Surviving: 122479 (61.27%) Dropped: 77420 (38.73%)
TrimmomaticSE: Completed successfully
TrimmomaticSE: Started with arguments:
 -threads 4 /Users/mingmingcao/Desktop/scRNAseq/scHBB/scHBB/7_samples/scHBB-RNP-T3_S5_L001_R2_001.fastq /Users/mingmingcao/Desktop/scRNAseq/scHBB/scHBB/7_samples/scHBB-RNP-T3_S5_L001_R2_001_trimmed.fastq ILLUMINACLIP:/Users/mingmingcao/Desktop/scRNAseq/scHBB/data/genotyping/Adaptors/scHBB_adapters.fa/:2:30:10 SLIDINGWINDOW:4:20 MINLEN:100
Using Long Clipping Sequence: 'AGATCGGAAGAGCGTCGTGTAGGGAAAGAGTGT'
Using Long Clipping Sequence: 'GCGATCTAGTGTAGATCTCGGTGGTCGCCGTATCATT'
ILLUMINACLIP: Using 0 prefix pairs, 1 forward/reverse sequences, 0 forward only sequences, 1 reverse only sequences
Quality encoding detected as phred33
Input Reads: 201860 Surviving: 118612 (58.76%) Dropped: 83248 (41.24%)
TrimmomaticSE: Completed successfully
TrimmomaticSE: Started with arguments:
 -threads 4 /Users/mingmingcao/Desktop/scRNAseq/scHBB/scHBB/7_samples/scHBB-UT-T1_S3_L001_R2_001.fastq /Users/mingmingcao/Desktop/scRNAseq/scHBB/scHBB/7_samples/scHBB-UT-T1_S3_L001_R2_001_trimmed.fastq ILLUMINACLIP:/Users/mingmingcao/Desktop/scRNAseq/scHBB/data/genotyping/Adaptors/scHBB_adapters.fa/:2:30:10 SLIDINGWINDOW:4:20 MINLEN:100
Using Long Clipping Sequence: 'AGATCGGAAGAGCGTCGTGTAGGGAAAGAGTGT'
Using Long Clipping Sequence: 'GCGATCTAGTGTAGATCTCGGTGGTCGCCGTATCATT'
ILLUMINACLIP: Using 0 prefix pairs, 1 forward/reverse sequences, 0 forward only sequences, 1 reverse only sequences
Quality encoding detected as phred33
Input Reads: 69627 Surviving: 31301 (44.96%) Dropped: 38326 (55.04%)
TrimmomaticSE: Completed successfully
"""


## around 40% reads dropped


/Users/mingmingcao/Desktop/Programs/vsearch/vsearch-2.22.1-macos-aarch64/bin/vsearch --cluster_size \
/Users/mingmingcao/Desktop/scRNAseq/scHBB/scHBB/7_samples/UMIs/scHBB_UT_T1_UMI.fa \
--id 0.8 --centroids \
/Users/mingmingcao/Desktop/scRNAseq/scHBB/scHBB/7_samples/UMIs_clustered/scHBB_UT_T1_UMI_centroids.fa \
--minseqlength 12;

awk '{
if (NR%2==1) print substr($0,2);
}' /Users/mingmingcao/Desktop/scRNAseq/scHBB/scHBB/7_samples/UMIs_clustered/scHBB_UT_T1_UMI_centroids.fa > /Users/mingmingcao/Desktop/scRNAseq/scHBB/scHBB/7_samples/UMIs_clustered/scHBB_UT_T1_UMI_centroids_ID.txt;


/Users/mingmingcao/Desktop/Programs/vsearch/vsearch-2.22.1-macos-aarch64/bin/vsearch --cluster_size \
/Users/mingmingcao/Desktop/scRNAseq/scHBB/scHBB/7_samples/UMIs/scHBB_RD_T1_UMI.fa \
--id 0.8 --centroids \
/Users/mingmingcao/Desktop/scRNAseq/scHBB/scHBB/7_samples/UMIs_clustered/scHBB_RD_T1_UMI_centroids.fa \
--minseqlength 12;

awk '{
if (NR%2==1) print substr($0,2);
}' /Users/mingmingcao/Desktop/scRNAseq/scHBB/scHBB/7_samples/UMIs_clustered/scHBB_RD_T1_UMI_centroids.fa > /Users/mingmingcao/Desktop/scRNAseq/scHBB/scHBB/7_samples/UMIs_clustered/scHBB_RD_T1_UMI_centroids_ID.txt;

/Users/mingmingcao/Desktop/Programs/vsearch/vsearch-2.22.1-macos-aarch64/bin/vsearch --cluster_size \
/Users/mingmingcao/Desktop/scRNAseq/scHBB/scHBB/7_samples/UMIs/scHBB_RNP_T1_UMI.fa \
--id 0.8 --centroids \
/Users/mingmingcao/Desktop/scRNAseq/scHBB/scHBB/7_samples/UMIs_clustered/scHBB_RNP_T1_UMI_centroids.fa \
--minseqlength 12;

awk '{
if (NR%2==1) print substr($0,2);
}' /Users/mingmingcao/Desktop/scRNAseq/scHBB/scHBB/7_samples/UMIs_clustered/scHBB_RNP_T1_UMI_centroids.fa > /Users/mingmingcao/Desktop/scRNAseq/scHBB/scHBB/7_samples/UMIs_clustered/scHBB_RNP_T1_UMI_centroids_ID.txt;

/Users/mingmingcao/Desktop/Programs/vsearch/vsearch-2.22.1-macos-aarch64/bin/vsearch --cluster_size \
/Users/mingmingcao/Desktop/scRNAseq/scHBB/scHBB/7_samples/UMIs/scHBB_RD_T3_UMI.fa \
--id 0.8 --centroids \
/Users/mingmingcao/Desktop/scRNAseq/scHBB/scHBB/7_samples/UMIs_clustered/scHBB_RD_T3_UMI_centroids.fa \
--minseqlength 12;

awk '{
if (NR%2==1) print substr($0,2);
}' /Users/mingmingcao/Desktop/scRNAseq/scHBB/scHBB/7_samples/UMIs_clustered/scHBB_RD_T3_UMI_centroids.fa > /Users/mingmingcao/Desktop/scRNAseq/scHBB/scHBB/7_samples/UMIs_clustered/scHBB_RD_T3_UMI_centroids_ID.txt;

/Users/mingmingcao/Desktop/Programs/vsearch/vsearch-2.22.1-macos-aarch64/bin/vsearch --cluster_size \
/Users/mingmingcao/Desktop/scRNAseq/scHBB/scHBB/7_samples/UMIs/scHBB_RNP_T2_UMI.fa \
--id 0.8 --centroids \
/Users/mingmingcao/Desktop/scRNAseq/scHBB/scHBB/7_samples/UMIs_clustered/scHBB_RNP_T2_UMI_centroids.fa \
--minseqlength 12;

awk '{
if (NR%2==1) print substr($0,2);
}' /Users/mingmingcao/Desktop/scRNAseq/scHBB/scHBB/7_samples/UMIs_clustered/scHBB_RNP_T2_UMI_centroids.fa > /Users/mingmingcao/Desktop/scRNAseq/scHBB/scHBB/7_samples/UMIs_clustered/scHBB_RNP_T2_UMI_centroids_ID.txt;

/Users/mingmingcao/Desktop/Programs/vsearch/vsearch-2.22.1-macos-aarch64/bin/vsearch --cluster_size \
/Users/mingmingcao/Desktop/scRNAseq/scHBB/scHBB/7_samples/UMIs/scHBB_RNP_T3_UMI.fa \
--id 0.8 --centroids \
/Users/mingmingcao/Desktop/scRNAseq/scHBB/scHBB/7_samples/UMIs_clustered/scHBB_RNP_T3_UMI_centroids.fa \
--minseqlength 12;

awk '{
if (NR%2==1) print substr($0,2);
}' /Users/mingmingcao/Desktop/scRNAseq/scHBB/scHBB/7_samples/UMIs_clustered/scHBB_RNP_T3_UMI_centroids.fa > /Users/mingmingcao/Desktop/scRNAseq/scHBB/scHBB/7_samples/UMIs_clustered/scHBB_RNP_T3_UMI_centroids_ID.txt;

/Users/mingmingcao/Desktop/Programs/vsearch/vsearch-2.22.1-macos-aarch64/bin/vsearch --cluster_size \
/Users/mingmingcao/Desktop/scRNAseq/scHBB/scHBB/7_samples/UMIs/scHBB_UT_T3_UMI.fa \
--id 0.8 --centroids \
/Users/mingmingcao/Desktop/scRNAseq/scHBB/scHBB/7_samples/UMIs_clustered/scHBB_UT_T3_UMI_centroids.fa \
--minseqlength 12;

awk '{
if (NR%2==1) print substr($0,2);
}' /Users/mingmingcao/Desktop/scRNAseq/scHBB/scHBB/7_samples/UMIs_clustered/scHBB_UT_T3_UMI_centroids.fa > /Users/mingmingcao/Desktop/scRNAseq/scHBB/scHBB/7_samples/UMIs_clustered/scHBB_UT_T3_UMI_centroids_ID.txt



"""
Reading file /Users/mingmingcao/Desktop/scRNAseq/scHBB/scHBB/7_samples/UMIs/scHBB_UT_T1_UMI.fa 100%
748224 nt in 62352 seqs, min 12, max 12, avg 12
Masking 100%
Sorting by abundance 100%
Counting k-mers 100%
Clustering 100%
Sorting clusters 100%
Writing clusters 100%
Clusters: 57734 Size min 1, max 10, avg 1.1
Singletons: 53757, 86.2% of seqs, 93.1% of clusters
vsearch v2.22.1_macos_aarch64, 32.0GB RAM, 10 cores
https://github.com/torognes/vsearch

Reading file /Users/mingmingcao/Desktop/scRNAseq/scHBB/scHBB/7_samples/UMIs/scHBB_RD_T1_UMI.fa 100%
1318368 nt in 109864 seqs, min 12, max 12, avg 12
Masking 100%
Sorting by abundance 100%
Counting k-mers 100%
Clustering 100%
Sorting clusters 100%
Writing clusters 100%
Clusters: 88897 Size min 1, max 16, avg 1.2
Singletons: 72702, 66.2% of seqs, 81.8% of clusters
vsearch v2.22.1_macos_aarch64, 32.0GB RAM, 10 cores
https://github.com/torognes/vsearch

Reading file /Users/mingmingcao/Desktop/scRNAseq/scHBB/scHBB/7_samples/UMIs/scHBB_RNP_T1_UMI.fa 100%
1978644 nt in 164887 seqs, min 12, max 12, avg 12
Masking 100%
Sorting by abundance 100%
Counting k-mers 100%
Clustering 100%
Sorting clusters 100%
Writing clusters 100%
Clusters: 114275 Size min 1, max 27, avg 1.4
Singletons: 80787, 49.0% of seqs, 70.7% of clusters
vsearch v2.22.1_macos_aarch64, 32.0GB RAM, 10 cores
https://github.com/torognes/vsearch

Reading file /Users/mingmingcao/Desktop/scRNAseq/scHBB/scHBB/7_samples/UMIs/scHBB_RD_T3_UMI.fa 100%
1561692 nt in 130141 seqs, min 12, max 12, avg 12
Masking 100%
Sorting by abundance 100%
Counting k-mers 100%
Clustering 100%
Sorting clusters 100%
Writing clusters 100%
Clusters: 128863 Size min 1, max 15, avg 1.0
Singletons: 127649, 98.1% of seqs, 99.1% of clusters
vsearch v2.22.1_macos_aarch64, 32.0GB RAM, 10 cores
https://github.com/torognes/vsearch

Reading file /Users/mingmingcao/Desktop/scRNAseq/scHBB/scHBB/7_samples/UMIs/scHBB_RNP_T2_UMI.fa 100%
2190996 nt in 182583 seqs, min 12, max 12, avg 12
Masking 100%
Sorting by abundance 100%
Counting k-mers 100%
Clustering 100%
Sorting clusters 100%
Writing clusters 100%
Clusters: 178259 Size min 1, max 20, avg 1.0
Singletons: 174141, 95.4% of seqs, 97.7% of clusters
vsearch v2.22.1_macos_aarch64, 32.0GB RAM, 10 cores
https://github.com/torognes/vsearch

Reading file /Users/mingmingcao/Desktop/scRNAseq/scHBB/scHBB/7_samples/UMIs/scHBB_RNP_T3_UMI.fa 100%
2213400 nt in 184450 seqs, min 12, max 12, avg 12
Masking 100%
Sorting by abundance 100%
Counting k-mers 100%
Clustering 100%
Sorting clusters 100%
Writing clusters 100%
Clusters: 181399 Size min 1, max 17, avg 1.0
Singletons: 178477, 96.8% of seqs, 98.4% of clusters
vsearch v2.22.1_macos_aarch64, 32.0GB RAM, 10 cores
https://github.com/torognes/vsearch

Reading file /Users/mingmingcao/Desktop/scRNAseq/scHBB/scHBB/7_samples/UMIs/scHBB_UT_T3_UMI.fa 100%
1841892 nt in 153491 seqs, min 12, max 12, avg 12
Masking 100%
Sorting by abundance 100%
Counting k-mers 100%
Clustering 100%
Sorting clusters 100%
Writing clusters 100%
Clusters: 152189 Size min 1, max 22, avg 1.0
Singletons: 150946, 98.3% of seqs, 99.2% of clusters
"""



python3 scHBB_UMI_consolidation.py '/Users/mingmingcao/Desktop/scRNAseq/scHBB/scHBB/7_samples/scHBB-UT-T3_S7_L001_R1_001_cut.fastq' '/Users/mingmingcao/Desktop/scRNAseq/scHBB/scHBB/7_samples/UMIs_clustered/scHBB_UT_T3_UMI_centroids_ID.txt' > '/Users/mingmingcao/Desktop/scRNAseq/scHBB/scHBB/7_samples/scHBB-UT-T3_S7_L001_R1_001_UMI.fastq' ;

python3 scHBB_UMI_consolidation.py '/Users/mingmingcao/Desktop/scRNAseq/scHBB/scHBB/7_samples/scHBB-UT-T1_S3_L001_R1_001_cut.fastq' '/Users/mingmingcao/Desktop/scRNAseq/scHBB/scHBB/7_samples/UMIs_clustered/scHBB_UT_T1_UMI_centroids_ID.txt' > '/Users/mingmingcao/Desktop/scRNAseq/scHBB/scHBB/7_samples/scHBB-UT-T1_S3_L001_R2_001_UMI.fastq' ;

python3 scHBB_UMI_consolidation.py '/Users/mingmingcao/Desktop/scRNAseq/scHBB/scHBB/7_samples/scHBB-RNP-T3_S5_L001_R1_001_cut.fastq' '/Users/mingmingcao/Desktop/scRNAseq/scHBB/scHBB/7_samples/UMIs_clustered/scHBB_RNP_T3_UMI_centroids_ID.txt' > '/Users/mingmingcao/Desktop/scRNAseq/scHBB/scHBB/7_samples/scHBB-RNP-T3_S5_L001_R2_001_UMI.fastq' ;

python3 scHBB_UMI_consolidation.py '/Users/mingmingcao/Desktop/scRNAseq/scHBB/scHBB/7_samples/scHBB-RNP-T2_S4_L001_R1_001_cut.fastq' '/Users/mingmingcao/Desktop/scRNAseq/scHBB/scHBB/7_samples/UMIs_clustered/scHBB_RNP_T2_UMI_centroids_ID.txt' > '/Users/mingmingcao/Desktop/scRNAseq/scHBB/scHBB/7_samples/scHBB-RNP-T2_S4_L001_R2_001_UMI.fastq' ;

python3 scHBB_UMI_consolidation.py '/Users/mingmingcao/Desktop/scRNAseq/scHBB/scHBB/7_samples/scHBB-RNP-T1_S1_L001_R1_001_cut.fastq' '/Users/mingmingcao/Desktop/scRNAseq/scHBB/scHBB/7_samples/UMIs_clustered/scHBB_RNP_T1_UMI_centroids_ID.txt' > '/Users/mingmingcao/Desktop/scRNAseq/scHBB/scHBB/7_samples/scHBB-RNP-T1_S1_L001_R2_001_UMI.fastq' ;

python3 scHBB_UMI_consolidation.py '/Users/mingmingcao/Desktop/scRNAseq/scHBB/scHBB/7_samples/scHBB-RD-T3_S6_L001_R1_001_cut.fastq' '/Users/mingmingcao/Desktop/scRNAseq/scHBB/scHBB/7_samples/UMIs_clustered/scHBB_RD_T3_UMI_centroids_ID.txt' > '/Users/mingmingcao/Desktop/scRNAseq/scHBB/scHBB/7_samples/scHBB-RD-T3_S6_L001_R2_001_UMI.fastq' ;

python3 scHBB_UMI_consolidation.py '/Users/mingmingcao/Desktop/scRNAseq/scHBB/scHBB/7_samples/scHBB-RD-T1_S2_L001_R1_001_cut.fastq' '/Users/mingmingcao/Desktop/scRNAseq/scHBB/scHBB/7_samples/UMIs_clustered/scHBB_RD_T1_UMI_centroids_ID.txt' > '/Users/mingmingcao/Desktop/scRNAseq/scHBB/scHBB/7_samples/scHBB-RD-T1_S2_L001_R2_001_UMI.fastq' 




python3 scHBB_pipeline.py '/Users/mingmingcao/Desktop/scRNAseq/scHBB/scHBB/7_samples/BCs/scHBB_UT_T3_BC.txt' '/Users/mingmingcao/Desktop/scRNAseq/scHBB/scHBB/7_samples/scHBB-UT-T3_S7_L001_R1_001_UMI.fastq' '/Users/mingmingcao/Desktop/scRNAseq/scHBB/scHBB/7_samples/scHBB-UT-T3_S7_L001_R2_001_trimmed.fastq' > '/Users/mingmingcao/Desktop/scRNAseq/scHBB/scHBB/7_samples/fasta/scHBB-UT-T3.fa';

python3 scHBB_pipeline.py '/Users/mingmingcao/Desktop/scRNAseq/scHBB/scHBB/7_samples/BCs/scHBB_UT_T1_BC.txt' '/Users/mingmingcao/Desktop/scRNAseq/scHBB/scHBB/7_samples/scHBB-UT-T1_S3_L001_R2_001_UMI.fastq' '/Users/mingmingcao/Desktop/scRNAseq/scHBB/scHBB/7_samples/scHBB-UT-T1_S3_L001_R2_001_trimmed.fastq' > '/Users/mingmingcao/Desktop/scRNAseq/scHBB/scHBB/7_samples/fasta/scHBB-UT-T1.fa';

python3 scHBB_pipeline.py '/Users/mingmingcao/Desktop/scRNAseq/scHBB/scHBB/7_samples/BCs/scHBB_RNP_T3_BC.txt' '/Users/mingmingcao/Desktop/scRNAseq/scHBB/scHBB/7_samples/scHBB-RNP-T3_S5_L001_R2_001_UMI.fastq' '/Users/mingmingcao/Desktop/scRNAseq/scHBB/scHBB/7_samples//scHBB-RNP-T3_S5_L001_R2_001_trimmed.fastq' > '/Users/mingmingcao/Desktop/scRNAseq/scHBB/scHBB/7_samples/fasta/scHBB-RNP-T3.fa';

python3 scHBB_pipeline.py '/Users/mingmingcao/Desktop/scRNAseq/scHBB/scHBB/7_samples/BCs/scHBB_RNP_T2_BC.txt' '/Users/mingmingcao/Desktop/scRNAseq/scHBB/scHBB/7_samples/scHBB-RNP-T2_S4_L001_R2_001_UMI.fastq' '/Users/mingmingcao/Desktop/scRNAseq/scHBB/scHBB/7_samples/scHBB-RNP-T2_S4_L001_R2_001_trimmed.fastq' > '/Users/mingmingcao/Desktop/scRNAseq/scHBB/scHBB/7_samples/fasta/scHBB-RNP-T2.fa';

python3 scHBB_pipeline.py '/Users/mingmingcao/Desktop/scRNAseq/scHBB/scHBB/7_samples/BCs/scHBB_RNP_T1_BC.txt' '/Users/mingmingcao/Desktop/scRNAseq/scHBB/scHBB/7_samples/scHBB-RNP-T1_S1_L001_R2_001_UMI.fastq' '/Users/mingmingcao/Desktop/scRNAseq/scHBB/scHBB/7_samples/scHBB-RNP-T1_S1_L001_R2_001_trimmed.fastq' > '/Users/mingmingcao/Desktop/scRNAseq/scHBB/scHBB/7_samples/fasta/scHBB-RNP-T1.fa';

python3 scHBB_pipeline.py '/Users/mingmingcao/Desktop/scRNAseq/scHBB/scHBB/7_samples/BCs/scHBB_RD_T3_BC.txt' '/Users/mingmingcao/Desktop/scRNAseq/scHBB/scHBB/7_samples/scHBB-RD-T3_S6_L001_R2_001_UMI.fastq' '/Users/mingmingcao/Desktop/scRNAseq/scHBB/scHBB/7_samples/scHBB-RD-T3_S6_L001_R2_001_trimmed.fastq' > '/Users/mingmingcao/Desktop/scRNAseq/scHBB/scHBB/7_samples/fasta/scHBB-RD-T3.fa';

python3 scHBB_pipeline.py '/Users/mingmingcao/Desktop/scRNAseq/scHBB/scHBB/7_samples/BCs/scHBB_RD_T1_BC.txt' '/Users/mingmingcao/Desktop/scRNAseq/scHBB/scHBB/7_samples/scHBB-RD-T1_S2_L001_R2_001_UMI.fastq' '/Users/mingmingcao/Desktop/scRNAseq/scHBB/scHBB/7_samples/scHBB-RD-T1_S2_L001_R2_001_trimmed.fastq' > '/Users/mingmingcao/Desktop/scRNAseq/scHBB/scHBB/7_samples/fasta/scHBB-RD-T1.fa'




/Users/mingmingcao/Desktop/Programs/minimap2/minimap2/minimap2 -ax splice \
/Users/mingmingcao/Desktop/scRNAseq/scHBB/data/reference/HBB_sc_cDNA_final_cell_bc_202301.fa \
/Users/mingmingcao/Desktop/scRNAseq/scHBB/scHBB/7_samples/fasta/scHBB-UT-T3.fa \
> /Users/mingmingcao/Desktop/scRNAseq/scHBB/scHBB/7_samples/aligned/scHBB-UT-T3.sam;

/Users/mingmingcao/Desktop/Programs/minimap2/minimap2/minimap2 -ax splice \
/Users/mingmingcao/Desktop/scRNAseq/scHBB/data/reference/HBB_sc_cDNA_final_cell_bc_202301.fa \
/Users/mingmingcao/Desktop/scRNAseq/scHBB/scHBB/7_samples/fasta/scHBB-UT-T1.fa \
> /Users/mingmingcao/Desktop/scRNAseq/scHBB/scHBB/7_samples/aligned/scHBB-UT-T1.sam;

/Users/mingmingcao/Desktop/Programs/minimap2/minimap2/minimap2 -ax splice \
/Users/mingmingcao/Desktop/scRNAseq/scHBB/data/reference/HBB_sc_cDNA_final_cell_bc_202301.fa \
/Users/mingmingcao/Desktop/scRNAseq/scHBB/scHBB/7_samples/fasta/scHBB-RNP-T3.fa \
> /Users/mingmingcao/Desktop/scRNAseq/scHBB/scHBB/7_samples/aligned/scHBB-RNP-T3.sam;

/Users/mingmingcao/Desktop/Programs/minimap2/minimap2/minimap2 -ax splice \
/Users/mingmingcao/Desktop/scRNAseq/scHBB/data/reference/HBB_sc_cDNA_final_cell_bc_202301.fa \
/Users/mingmingcao/Desktop/scRNAseq/scHBB/scHBB/7_samples/fasta/scHBB-RNP-T2.fa \
> /Users/mingmingcao/Desktop/scRNAseq/scHBB/scHBB/7_samples/aligned/scHBB-RNP-T2.sam;

/Users/mingmingcao/Desktop/Programs/minimap2/minimap2/minimap2 -ax splice \
/Users/mingmingcao/Desktop/scRNAseq/scHBB/data/reference/HBB_sc_cDNA_final_cell_bc_202301.fa \
/Users/mingmingcao/Desktop/scRNAseq/scHBB/scHBB/7_samples/fasta/scHBB-RNP-T1.fa \
> /Users/mingmingcao/Desktop/scRNAseq/scHBB/scHBB/7_samples/aligned/scHBB-RNP-T1.sam;

/Users/mingmingcao/Desktop/Programs/minimap2/minimap2/minimap2 -ax splice \
/Users/mingmingcao/Desktop/scRNAseq/scHBB/data/reference/HBB_sc_cDNA_final_cell_bc_202301.fa \
/Users/mingmingcao/Desktop/scRNAseq/scHBB/scHBB/7_samples/fasta/scHBB-RD-T3.fa \
> /Users/mingmingcao/Desktop/scRNAseq/scHBB/scHBB/7_samples/aligned/scHBB-RD-T3.sam;

/Users/mingmingcao/Desktop/Programs/minimap2/minimap2/minimap2 -ax splice \
/Users/mingmingcao/Desktop/scRNAseq/scHBB/data/reference/HBB_sc_cDNA_final_cell_bc_202301.fa \
/Users/mingmingcao/Desktop/scRNAseq/scHBB/scHBB/7_samples/fasta/scHBB-RD-T1.fa \
> /Users/mingmingcao/Desktop/scRNAseq/scHBB/scHBB/7_samples/aligned/scHBB-RD-T1.sam


python3 scHBB_class.py '/Users/mingmingcao/Desktop/scRNAseq/scHBB/scHBB/7_samples/aligned/scHBB-UT-T3.sam' '/Users/mingmingcao/Desktop/scRNAseq/scHBB/scHBB/7_samples/BCs/scHBB_UT_T3_BC.txt' > '/Users/mingmingcao/Desktop/scRNAseq/scHBB/scHBB/7_samples/genotying_output/scHBB_UT_T3_output.txt';

python3 scHBB_class.py '/Users/mingmingcao/Desktop/scRNAseq/scHBB/scHBB/7_samples/aligned/scHBB-UT-T1.sam' '/Users/mingmingcao/Desktop/scRNAseq/scHBB/scHBB/7_samples/BCs/scHBB_UT_T1_BC.txt' > '/Users/mingmingcao/Desktop/scRNAseq/scHBB/scHBB/7_samples/genotying_output/scHBB_UT_T1_output.txt';

python3 scHBB_class.py '/Users/mingmingcao/Desktop/scRNAseq/scHBB/scHBB/7_samples/aligned/scHBB-RNP-T3.sam' '/Users/mingmingcao/Desktop/scRNAseq/scHBB/scHBB/7_samples/BCs/scHBB_RNP_T3_BC.txt' > '/Users/mingmingcao/Desktop/scRNAseq/scHBB/scHBB/7_samples/genotying_output/scHBB_RNP_T3_output.txt';

python3 scHBB_class.py '/Users/mingmingcao/Desktop/scRNAseq/scHBB/scHBB/7_samples/aligned/scHBB-RNP-T2.sam' '/Users/mingmingcao/Desktop/scRNAseq/scHBB/scHBB/7_samples/BCs/scHBB_RNP_T2_BC.txt' > '/Users/mingmingcao/Desktop/scRNAseq/scHBB/scHBB/7_samples/genotying_output/scHBB_RNP_T2_output.txt';

python3 scHBB_class.py '/Users/mingmingcao/Desktop/scRNAseq/scHBB/scHBB/7_samples/aligned/scHBB-RNP-T1.sam' '/Users/mingmingcao/Desktop/scRNAseq/scHBB/scHBB/7_samples/BCs/scHBB_RNP_T1_BC.txt' > '/Users/mingmingcao/Desktop/scRNAseq/scHBB/scHBB/7_samples/genotying_output/scHBB_RNP_T1_output.txt';

python3 scHBB_class.py '/Users/mingmingcao/Desktop/scRNAseq/scHBB/scHBB/7_samples/aligned/scHBB-RD-T3.sam' '/Users/mingmingcao/Desktop/scRNAseq/scHBB/scHBB/7_samples/BCs/scHBB_RD_T3_BC.txt' > '/Users/mingmingcao/Desktop/scRNAseq/scHBB/scHBB/7_samples/genotying_output/scHBB_RD_T3_output.txt';

python3 scHBB_class.py '/Users/mingmingcao/Desktop/scRNAseq/scHBB/scHBB/7_samples/aligned/scHBB-RD-T1.sam' '/Users/mingmingcao/Desktop/scRNAseq/scHBB/scHBB/7_samples/BCs/scHBB_RD_T1_BC.txt' > '/Users/mingmingcao/Desktop/scRNAseq/scHBB/scHBB/7_samples/genotying_output/scHBB_RD_T1_output.txt'


/Users/mingmingcao/Desktop/scRNAseq/scHBB/scHBB/7_samples/genotying_output/RD_T1_barcodes.tsv

python3 scHBB_class.py '/Users/mingmingcao/Desktop/scRNAseq/scHBB/scHBB/7_samples/aligned/scHBB-RD-T1.sam' '/Users/mingmingcao/Desktop/scRNAseq/scHBB/scHBB/7_samples/genotying_output/RD_T1_barcodes.tsv' > '/Users/mingmingcao/Desktop/scRNAseq/scHBB/scHBB/7_samples/genotying_output/scHBB_RD_T1_output.txt'

```



Notes for presentation

cell numberes before filtering: 6558 4055

cell numberes after filtering: scHBB_RNP_T3  scHBB_UT_T3         6161         3600 

```shell
python3 scHBB_pipeline.py -r1 /Users/mingmingcao/Desktop/scRNAseq/scHBB/1_18_23_higher_read_scRNA_HBB_genotype_data/scHBB_RNP_T3_S5_L001_R1_001.fastq -r2 /Users/mingmingcao/Desktop/scRNAseq/scHBB/1_18_23_higher_read_scRNA_HBB_genotype_data/scHBB_RNP_T3_S5_L001_R2_001.fastq -bc /Users/mingmingcao/Desktop/scRNAseq/scHBB/scHBB/7_samples_transcriptome/scHBB_RNPvsUT_BCs.csv -g /Users/mingmingcao/Desktop/scRNAseq/scHBB/data/reference/HBB_sc_cDNA_final_cell_bc_202301.fa > /Users/mingmingcao/Desktop/scRNAseq/scHBB/scHBB/7_samples_transcriptome/RNP_T3_genotyping_output.txt
```



```shell
usage: scHBB_pipeline.py [-h] -r1 READ1 -r2 READ2 [-ap ADAPTOR] -bc BARCODE -g REFERENCE [-p PROJECT] -t TYPES -c CUTSITE [-cg CLONAL]

optional arguments:
  -h, --help            show this help message and exit
  -r1 READ1, --read1 READ1
                        [Required] Read 1 sequence file, 28bp, including UMI and cell barcode, <.fastq or .fastq.gz>
  -r2 READ2, --read2 READ2
                        [Required] Read 2 sequence file, transcript sequence, typically >= 50bp, <.fastq or .fastq.gz>
  -ap ADAPTOR, --adaptor ADAPTOR
                        [Optional] Adaptor file for Read 2 trimming, <.fasta>
  -bc BARCODE, --barcode BARCODE
                        [Required] Cell barcodes. Typically from filtered transcriptome data for single cell analysis. <.csv or .txt>
  -g REFERENCE, --reference REFERENCE
                        [Required] Reference of expected PCR product of genotyping. Pre-indexed .fasta
  -p PROJECT, --project PROJECT
                        [Optional] Seurat project name (orig.ident) labeled in cell barcodes.
  -t TYPES, --types TYPES
                        [Required] Umodefied region name and sequence and HDR or any other modified regions. Format:type1_sequence1,type2_sequence2....
  -c CUTSITE, --cutsite CUTSITE
                        [Required] Cutsite position in reference.
  -cg CLONAL, --clonal CLONAL
                        Mode for clonal genotyping. .fastq
```

##### NOTEs20230125

Slide: QC 

- If the filtered cells are real dying cells, we need to extend the harvesting date to weeks later.

```shell
python3 scHBB_pipeline.py -r1 /Users/mingmingcao/Desktop/scRNAseq/scHBB/scHBB/RNP_T3_high/scHBB-RNP-T3_S1_L001_R1_001.fastq -r2 /Users/mingmingcao/Desktop/scRNAseq/scHBB/scHBB/RNP_T3_high/scHBB-RNP-T3_S1_L001_R2_001.fastq -bc /Users/mingmingcao/Desktop/scRNAseq/scHBB/scHBB/7_samples_transcriptome/scHBB_RNP3_BCs.csv -g /Users/mingmingcao/Desktop/scRNAseq/scHBB/data/reference/HBB_sc_cDNA_final_cell_bc_202301.fa > /Users/mingmingcao/Desktop/scRNAseq/scHBB/scHBB/7_samples_transcriptome/RNP_T3_genotyping_output_high.txt
```

Bug fixed: 

Total reads < 2: (old filter before UMI consolidation) TTGTGGATCTCCATAT

UMI consolidation: 

22542219 12896330
22542219 12896294

For now, the most time consuming step is UMI consolidation which is limited by usearch



Very weired bug



##### NOTEs20230131 Clonal genotypes

```shell
/Users/mingmingcao/Desktop/Software/FLASH/FLASH-1.2.11/flash -M 300 RNP-plate1-RNA-C11_S32_L001_R1_001.fastq RNP-plate1-RNA-C11_S32_L001_R2_001.fastq -o c11;

/Users/mingmingcao/Desktop/Software/FLASH/FLASH-1.2.11/flash -M 300 RNP-plate1-RNA-C14_S33_L001_R1_001.fastq RNP-plate1-RNA-C14_S33_L001_R2_001.fastq -o c14;

/Users/mingmingcao/Desktop/Software/FLASH/FLASH-1.2.11/flash -M 300 RNP-plate1-RNA-C15_S34_L001_R1_001.fastq RNP-plate1-RNA-C15_S34_L001_R2_001.fastq -o c15;

/Users/mingmingcao/Desktop/Software/FLASH/FLASH-1.2.11/flash -M 300 RNP-plate1-RNA-C16_S35_L001_R1_001.fastq RNP-plate1-RNA-C16_S35_L001_R2_001.fastq -o c16;

/Users/mingmingcao/Desktop/Software/FLASH/FLASH-1.2.11/flash -M 300 RNP-plate1-RNA-C17_S36_L001_R1_001.fastq RNP-plate1-RNA-C17_S36_L001_R2_001.fastq -o c17;

/Users/mingmingcao/Desktop/Software/FLASH/FLASH-1.2.11/flash -M 300 RNP-plate1-RNA-C19_S37_L001_R1_001.fastq RNP-plate1-RNA-C19_S37_L001_R2_001.fastq -o c19;

/Users/mingmingcao/Desktop/Software/FLASH/FLASH-1.2.11/flash -M 300 RNP-plate1-RNA-C21_S38_L001_R1_001.fastq RNP-plate1-RNA-C21_S38_L001_R2_001.fastq -o c21;

/Users/mingmingcao/Desktop/Software/FLASH/FLASH-1.2.11/flash -M 300 RNP-plate1-RNA-C23_S39_L001_R1_001.fastq RNP-plate1-RNA-C23_S39_L001_R2_001.fastq -o c23;

/Users/mingmingcao/Desktop/Software/FLASH/FLASH-1.2.11/flash -M 300 RNP-plate1-RNA-C25_S40_L001_R1_001.fastq RNP-plate1-RNA-C25_S40_L001_R2_001.fastq -o c25;

/Users/mingmingcao/Desktop/Software/FLASH/FLASH-1.2.11/flash -M 300 RNP-plate1-RNA-C26_S41_L001_R1_001.fastq RNP-plate1-RNA-C26_S41_L001_R2_001.fastq -o c26;

/Users/mingmingcao/Desktop/Software/FLASH/FLASH-1.2.11/flash -M 300 RNP-plate1-RNA-C29_S42_L001_R1_001.fastq RNP-plate1-RNA-C29_S42_L001_R2_001.fastq -o c29;

/Users/mingmingcao/Desktop/Software/FLASH/FLASH-1.2.11/flash -M 300 RNP-plate1-RNA-C31_S43_L001_R1_001.fastq RNP-plate1-RNA-C31_S43_L001_R2_001.fastq -o c31;

/Users/mingmingcao/Desktop/Software/FLASH/FLASH-1.2.11/flash -M 300 RNP-plate1-RNA-C32_S44_L001_R1_001.fastq RNP-plate1-RNA-C32_S44_L001_R2_001.fastq -o c32;

/Users/mingmingcao/Desktop/Software/FLASH/FLASH-1.2.11/flash -M 300 RNP-plate1-RNA-C34_S45_L001_R1_001.fastq RNP-plate1-RNA-C34_S45_L001_R2_001.fastq -o c34

/Users/mingmingcao/Desktop/Software/FLASH/FLASH-1.2.11/flash -M 300 RNP-plate1-RNA-C35_S46_L001_R1_001.fastq RNP-plate1-RNA-C35_S46_L001_R2_001.fastq -o c35;

/Users/mingmingcao/Desktop/Software/FLASH/FLASH-1.2.11/flash -M 300 RNP-plate1-RNA-C37_S47_L001_R1_001.fastq RNP-plate1-RNA-C37_S47_L001_R2_001.fastq -o c37;

/Users/mingmingcao/Desktop/Software/FLASH/FLASH-1.2.11/flash -M 300 RNP-plate1-RNA-C41_S48_L001_R1_001.fastq RNP-plate1-RNA-C41_S48_L001_R2_001.fastq -o c41;

/Users/mingmingcao/Desktop/Software/FLASH/FLASH-1.2.11/flash -M 300 RNP-plate1-RNA-C44_S49_L001_R1_001.fastq RNP-plate1-RNA-C44_S49_L001_R2_001.fastq -o c44;

/Users/mingmingcao/Desktop/Software/FLASH/FLASH-1.2.11/flash -M 300 RNP-plate1-RNA-C45_S50_L001_R1_001.fastq RNP-plate1-RNA-C45_S50_L001_R2_001.fastq -o c45;

/Users/mingmingcao/Desktop/Software/FLASH/FLASH-1.2.11/flash -M 300 RNP-plate1-RNA-C46_S51_L001_R1_001.fastq RNP-plate1-RNA-C46_S51_L001_R2_001.fastq -o c46;

/Users/mingmingcao/Desktop/Software/FLASH/FLASH-1.2.11/flash -M 300 RNP-plate1-RNA-C47_S52_L001_R1_001.fastq RNP-plate1-RNA-C47_S52_L001_R2_001.fastq -o c47;

/Users/mingmingcao/Desktop/Software/FLASH/FLASH-1.2.11/flash -M 300 RNP-plate1-RNA-C49_S53_L001_R1_001.fastq RNP-plate1-RNA-C49_S53_L001_R2_001.fastq -o c49;

/Users/mingmingcao/Desktop/Software/FLASH/FLASH-1.2.11/flash -M 300 RNP-plate1-RNA-C50_S54_L001_R1_001.fastq RNP-plate1-RNA-C50_S54_L001_R2_001.fastq -o c50;

/Users/mingmingcao/Desktop/Software/FLASH/FLASH-1.2.11/flash -M 300 RNP-plate1-RNA-C51_S55_L001_R1_001.fastq RNP-plate1-RNA-C51_S55_L001_R2_001.fastq -o c51;

/Users/mingmingcao/Desktop/Software/FLASH/FLASH-1.2.11/flash -M 300 RNP-plate1-RNA-C53_S56_L001_R1_001.fastq RNP-plate1-RNA-C53_S56_L001_R2_001.fastq -o c53;

/Users/mingmingcao/Desktop/Software/FLASH/FLASH-1.2.11/flash -M 300 RNP-plate1-RNA-C56_S57_L001_R1_001.fastq RNP-plate1-RNA-C56_S57_L001_R2_001.fastq -o c56;

/Users/mingmingcao/Desktop/Software/FLASH/FLASH-1.2.11/flash -M 300 RNP-plate1-RNA-C57_S58_L001_R1_001.fastq RNP-plate1-RNA-C57_S58_L001_R2_001.fastq -o c57;

/Users/mingmingcao/Desktop/Software/FLASH/FLASH-1.2.11/flash -M 300 RNP-plate1-RNA-C59_S59_L001_R1_001.fastq RNP-plate1-RNA-C59_S59_L001_R2_001.fastq -o c59;

/Users/mingmingcao/Desktop/Software/FLASH/FLASH-1.2.11/flash -M 300 RNP-plate1-RNA-C60_S60_L001_R1_001.fastq RNP-plate1-RNA-C60_S60_L001_R2_001.fastq -o c60;

/Users/mingmingcao/Desktop/Software/FLASH/FLASH-1.2.11/flash -M 300 RNP-plate1-RNA-C6_S29_L001_R1_001.fastq RNP-plate1-RNA-C6_S29_L001_R2_001.fastq -o c6;

/Users/mingmingcao/Desktop/Software/FLASH/FLASH-1.2.11/flash -M 300 RNP-plate1-RNA-C7_S30_L001_R1_001.fastq RNP-plate1-RNA-C7_S30_L001_R2_001.fastq -o c7;

/Users/mingmingcao/Desktop/Software/FLASH/FLASH-1.2.11/flash -M 300 RNP-plate1-RNA-C8_S31_L001_R1_001.fastq RNP-plate1-RNA-C8_S31_L001_R2_001.fastq -o c8


```



```shell
python3 scHBB_pipeline.py -r1 0 -r2 0 -bc 0 -g /Users/mingmingcao/Desktop/scRNAseq/scHBB/data/reference/HBB_sc_cDNA_final_cell_bc_202301.fa -t SCD_CCTGTGGAG,HBD_CCTGAGGAG,HDR_CCTGAAGAG -c 137 -cg /Users/mingmingcao/Desktop/scRNAseq/scHBB/scHBB/32Clonal/1_15_23_HSPC_RNP1_HBB_RNA_clonal_genotye_32clones/fastq_files_for_32_clones/merged/c11.extendedFrags.fastq;

python3 scHBB_pipeline.py -r1 0 -r2 0 -bc 0 -g /Users/mingmingcao/Desktop/scRNAseq/scHBB/data/reference/HBB_sc_cDNA_final_cell_bc_202301.fa -t SCD_CCTGTGGAG,HBD_CCTGAGGAG,HDR_CCTGAAGAG -c 137 -cg /Users/mingmingcao/Desktop/scRNAseq/scHBB/scHBB/32Clonal/1_15_23_HSPC_RNP1_HBB_RNA_clonal_genotye_32clones/fastq_files_for_32_clones/merged/c19.extendedFrags.fastq;

python3 scHBB_pipeline.py -r1 0 -r2 0 -bc 0 -g /Users/mingmingcao/Desktop/scRNAseq/scHBB/data/reference/HBB_sc_cDNA_final_cell_bc_202301.fa -t SCD_CCTGTGGAG,HBD_CCTGAGGAG,HDR_CCTGAAGAG -c 137 -cg /Users/mingmingcao/Desktop/scRNAseq/scHBB/scHBB/32Clonal/1_15_23_HSPC_RNP1_HBB_RNA_clonal_genotye_32clones/fastq_files_for_32_clones/merged/c23.extendedFrags.fastq;

python3 scHBB_pipeline.py -r1 0 -r2 0 -bc 0 -g /Users/mingmingcao/Desktop/scRNAseq/scHBB/data/reference/HBB_sc_cDNA_final_cell_bc_202301.fa -t SCD_CCTGTGGAG,HBD_CCTGAGGAG,HDR_CCTGAAGAG -c 137 -cg /Users/mingmingcao/Desktop/scRNAseq/scHBB/scHBB/32Clonal/1_15_23_HSPC_RNP1_HBB_RNA_clonal_genotye_32clones/fastq_files_for_32_clones/merged/c17.extendedFrags.fastq;

python3 scHBB_pipeline.py -r1 0 -r2 0 -bc 0 -g /Users/mingmingcao/Desktop/scRNAseq/scHBB/data/reference/HBB_sc_cDNA_final_cell_bc_202301.fa -t SCD_CCTGTGGAG,HBD_CCTGAGGAG,HDR_CCTGAAGAG -c 137 -cg /Users/mingmingcao/Desktop/scRNAseq/scHBB/scHBB/32Clonal/1_15_23_HSPC_RNP1_HBB_RNA_clonal_genotye_32clones/fastq_files_for_32_clones/merged/c25.extendedFrags.fastq;

python3 scHBB_pipeline.py -r1 0 -r2 0 -bc 0 -g /Users/mingmingcao/Desktop/scRNAseq/scHBB/data/reference/HBB_sc_cDNA_final_cell_bc_202301.fa -t SCD_CCTGTGGAG,HBD_CCTGAGGAG,HDR_CCTGAAGAG -c 137 -cg /Users/mingmingcao/Desktop/scRNAseq/scHBB/scHBB/32Clonal/1_15_23_HSPC_RNP1_HBB_RNA_clonal_genotye_32clones/fastq_files_for_32_clones/merged/c26.extendedFrags.fastq;

python3 scHBB_pipeline.py -r1 0 -r2 0 -bc 0 -g /Users/mingmingcao/Desktop/scRNAseq/scHBB/data/reference/HBB_sc_cDNA_final_cell_bc_202301.fa -t SCD_CCTGTGGAG,HBD_CCTGAGGAG,HDR_CCTGAAGAG -c 137 -cg /Users/mingmingcao/Desktop/scRNAseq/scHBB/scHBB/32Clonal/1_15_23_HSPC_RNP1_HBB_RNA_clonal_genotye_32clones/fastq_files_for_32_clones/merged/c51.extendedFrags.fastq;

python3 scHBB_pipeline.py -r1 0 -r2 0 -bc 0 -g /Users/mingmingcao/Desktop/scRNAseq/scHBB/data/reference/HBB_sc_cDNA_final_cell_bc_202301.fa -t SCD_CCTGTGGAG,HBD_CCTGAGGAG,HDR_CCTGAAGAG -c 137 -cg /Users/mingmingcao/Desktop/scRNAseq/scHBB/scHBB/32Clonal/1_15_23_HSPC_RNP1_HBB_RNA_clonal_genotye_32clones/fastq_files_for_32_clones/merged/c21.extendedFrags.fastq;

python3 scHBB_pipeline.py -r1 0 -r2 0 -bc 0 -g /Users/mingmingcao/Desktop/scRNAseq/scHBB/data/reference/HBB_sc_cDNA_final_cell_bc_202301.fa -t SCD_CCTGTGGAG,HBD_CCTGAGGAG,HDR_CCTGAAGAG -c 137 -cg /Users/mingmingcao/Desktop/scRNAseq/scHBB/scHBB/32Clonal/1_15_23_HSPC_RNP1_HBB_RNA_clonal_genotye_32clones/fastq_files_for_32_clones/merged/c41.extendedFrags.fastq;

python3 scHBB_pipeline.py -r1 0 -r2 0 -bc 0 -g /Users/mingmingcao/Desktop/scRNAseq/scHBB/data/reference/HBB_sc_cDNA_final_cell_bc_202301.fa -t SCD_CCTGTGGAG,HBD_CCTGAGGAG,HDR_CCTGAAGAG -c 137 -cg /Users/mingmingcao/Desktop/scRNAseq/scHBB/scHBB/32Clonal/1_15_23_HSPC_RNP1_HBB_RNA_clonal_genotye_32clones/fastq_files_for_32_clones/merged/c56.extendedFrags.fastq;

python3 scHBB_pipeline.py -r1 0 -r2 0 -bc 0 -g /Users/mingmingcao/Desktop/scRNAseq/scHBB/data/reference/HBB_sc_cDNA_final_cell_bc_202301.fa -t SCD_CCTGTGGAG,HBD_CCTGAGGAG,HDR_CCTGAAGAG -c 137 -cg /Users/mingmingcao/Desktop/scRNAseq/scHBB/scHBB/32Clonal/1_15_23_HSPC_RNP1_HBB_RNA_clonal_genotye_32clones/fastq_files_for_32_clones/merged/c60.extendedFrags.fastq;

python3 scHBB_pipeline.py -r1 0 -r2 0 -bc 0 -g /Users/mingmingcao/Desktop/scRNAseq/scHBB/data/reference/HBB_sc_cDNA_final_cell_bc_202301.fa -t SCD_CCTGTGGAG,HBD_CCTGAGGAG,HDR_CCTGAAGAG -c 137 -cg /Users/mingmingcao/Desktop/scRNAseq/scHBB/scHBB/32Clonal/1_15_23_HSPC_RNP1_HBB_RNA_clonal_genotye_32clones/fastq_files_for_32_clones/merged/c45.extendedFrags.fastq;

python3 scHBB_pipeline.py -r1 0 -r2 0 -bc 0 -g /Users/mingmingcao/Desktop/scRNAseq/scHBB/data/reference/HBB_sc_cDNA_final_cell_bc_202301.fa -t SCD_CCTGTGGAG,HBD_CCTGAGGAG,HDR_CCTGAAGAG -c 137 -cg /Users/mingmingcao/Desktop/scRNAseq/scHBB/scHBB/32Clonal/1_15_23_HSPC_RNP1_HBB_RNA_clonal_genotye_32clones/fastq_files_for_32_clones/merged/c29.extendedFrags.fastq;

python3 scHBB_pipeline.py -r1 0 -r2 0 -bc 0 -g /Users/mingmingcao/Desktop/scRNAseq/scHBB/data/reference/HBB_sc_cDNA_final_cell_bc_202301.fa -t SCD_CCTGTGGAG,HBD_CCTGAGGAG,HDR_CCTGAAGAG -c 137 -cg /Users/mingmingcao/Desktop/scRNAseq/scHBB/scHBB/32Clonal/1_15_23_HSPC_RNP1_HBB_RNA_clonal_genotye_32clones/fastq_files_for_32_clones/merged/c59.extendedFrags.fastq;

python3 scHBB_pipeline.py -r1 0 -r2 0 -bc 0 -g /Users/mingmingcao/Desktop/scRNAseq/scHBB/data/reference/HBB_sc_cDNA_final_cell_bc_202301.fa -t SCD_CCTGTGGAG,HBD_CCTGAGGAG,HDR_CCTGAAGAG -c 137 -cg /Users/mingmingcao/Desktop/scRNAseq/scHBB/scHBB/32Clonal/1_15_23_HSPC_RNP1_HBB_RNA_clonal_genotye_32clones/fastq_files_for_32_clones/merged/c57.extendedFrags.fastq;

python3 scHBB_pipeline.py -r1 0 -r2 0 -bc 0 -g /Users/mingmingcao/Desktop/scRNAseq/scHBB/data/reference/HBB_sc_cDNA_final_cell_bc_202301.fa -t SCD_CCTGTGGAG,HBD_CCTGAGGAG,HDR_CCTGAAGAG -c 137 -cg /Users/mingmingcao/Desktop/scRNAseq/scHBB/scHBB/32Clonal/1_15_23_HSPC_RNP1_HBB_RNA_clonal_genotye_32clones/fastq_files_for_32_clones/merged/c7.extendedFrags.fastq;

python3 scHBB_pipeline.py -r1 0 -r2 0 -bc 0 -g /Users/mingmingcao/Desktop/scRNAseq/scHBB/data/reference/HBB_sc_cDNA_final_cell_bc_202301.fa -t SCD_CCTGTGGAG,HBD_CCTGAGGAG,HDR_CCTGAAGAG -c 137 -cg /Users/mingmingcao/Desktop/scRNAseq/scHBB/scHBB/32Clonal/1_15_23_HSPC_RNP1_HBB_RNA_clonal_genotye_32clones/fastq_files_for_32_clones/merged/c35.extendedFrags.fastq;

python3 scHBB_pipeline.py -r1 0 -r2 0 -bc 0 -g /Users/mingmingcao/Desktop/scRNAseq/scHBB/data/reference/HBB_sc_cDNA_final_cell_bc_202301.fa -t SCD_CCTGTGGAG,HBD_CCTGAGGAG,HDR_CCTGAAGAG -c 137 -cg /Users/mingmingcao/Desktop/scRNAseq/scHBB/scHBB/32Clonal/1_15_23_HSPC_RNP1_HBB_RNA_clonal_genotye_32clones/fastq_files_for_32_clones/merged/c31.extendedFrags.fastq;

python3 scHBB_pipeline.py -r1 0 -r2 0 -bc 0 -g /Users/mingmingcao/Desktop/scRNAseq/scHBB/data/reference/HBB_sc_cDNA_final_cell_bc_202301.fa -t SCD_CCTGTGGAG,HBD_CCTGAGGAG,HDR_CCTGAAGAG -c 137 -cg /Users/mingmingcao/Desktop/scRNAseq/scHBB/scHBB/32Clonal/1_15_23_HSPC_RNP1_HBB_RNA_clonal_genotye_32clones/fastq_files_for_32_clones/merged/c14.extendedFrags.fastq;

python3 scHBB_pipeline.py -r1 0 -r2 0 -bc 0 -g /Users/mingmingcao/Desktop/scRNAseq/scHBB/data/reference/HBB_sc_cDNA_final_cell_bc_202301.fa -t SCD_CCTGTGGAG,HBD_CCTGAGGAG,HDR_CCTGAAGAG -c 137 -cg /Users/mingmingcao/Desktop/scRNAseq/scHBB/scHBB/32Clonal/1_15_23_HSPC_RNP1_HBB_RNA_clonal_genotye_32clones/fastq_files_for_32_clones/merged/c49.extendedFrags.fastq;

python3 scHBB_pipeline.py -r1 0 -r2 0 -bc 0 -g /Users/mingmingcao/Desktop/scRNAseq/scHBB/data/reference/HBB_sc_cDNA_final_cell_bc_202301.fa -t SCD_CCTGTGGAG,HBD_CCTGAGGAG,HDR_CCTGAAGAG -c 137 -cg /Users/mingmingcao/Desktop/scRNAseq/scHBB/scHBB/32Clonal/1_15_23_HSPC_RNP1_HBB_RNA_clonal_genotye_32clones/fastq_files_for_32_clones/merged/c6.extendedFrags.fastq;

python3 scHBB_pipeline.py -r1 0 -r2 0 -bc 0 -g /Users/mingmingcao/Desktop/scRNAseq/scHBB/data/reference/HBB_sc_cDNA_final_cell_bc_202301.fa -t SCD_CCTGTGGAG,HBD_CCTGAGGAG,HDR_CCTGAAGAG -c 137 -cg /Users/mingmingcao/Desktop/scRNAseq/scHBB/scHBB/32Clonal/1_15_23_HSPC_RNP1_HBB_RNA_clonal_genotye_32clones/fastq_files_for_32_clones/merged/c37.extendedFrags.fastq;

python3 scHBB_pipeline.py -r1 0 -r2 0 -bc 0 -g /Users/mingmingcao/Desktop/scRNAseq/scHBB/data/reference/HBB_sc_cDNA_final_cell_bc_202301.fa -t SCD_CCTGTGGAG,HBD_CCTGAGGAG,HDR_CCTGAAGAG -c 137 -cg /Users/mingmingcao/Desktop/scRNAseq/scHBB/scHBB/32Clonal/1_15_23_HSPC_RNP1_HBB_RNA_clonal_genotye_32clones/fastq_files_for_32_clones/merged/c46.extendedFrags.fastq;

python3 scHBB_pipeline.py -r1 0 -r2 0 -bc 0 -g /Users/mingmingcao/Desktop/scRNAseq/scHBB/data/reference/HBB_sc_cDNA_final_cell_bc_202301.fa -t SCD_CCTGTGGAG,HBD_CCTGAGGAG,HDR_CCTGAAGAG -c 137 -cg /Users/mingmingcao/Desktop/scRNAseq/scHBB/scHBB/32Clonal/1_15_23_HSPC_RNP1_HBB_RNA_clonal_genotye_32clones/fastq_files_for_32_clones/merged/c16.extendedFrags.fastq;

python3 scHBB_pipeline.py -r1 0 -r2 0 -bc 0 -g /Users/mingmingcao/Desktop/scRNAseq/scHBB/data/reference/HBB_sc_cDNA_final_cell_bc_202301.fa -t SCD_CCTGTGGAG,HBD_CCTGAGGAG,HDR_CCTGAAGAG -c 137 -cg /Users/mingmingcao/Desktop/scRNAseq/scHBB/scHBB/32Clonal/1_15_23_HSPC_RNP1_HBB_RNA_clonal_genotye_32clones/fastq_files_for_32_clones/merged/c32.extendedFrags.fastq;

python3 scHBB_pipeline.py -r1 0 -r2 0 -bc 0 -g /Users/mingmingcao/Desktop/scRNAseq/scHBB/data/reference/HBB_sc_cDNA_final_cell_bc_202301.fa -t SCD_CCTGTGGAG,HBD_CCTGAGGAG,HDR_CCTGAAGAG -c 137 -cg /Users/mingmingcao/Desktop/scRNAseq/scHBB/scHBB/32Clonal/1_15_23_HSPC_RNP1_HBB_RNA_clonal_genotye_32clones/fastq_files_for_32_clones/merged/c53.extendedFrags.fastq;

python3 scHBB_pipeline.py -r1 0 -r2 0 -bc 0 -g /Users/mingmingcao/Desktop/scRNAseq/scHBB/data/reference/HBB_sc_cDNA_final_cell_bc_202301.fa -t SCD_CCTGTGGAG,HBD_CCTGAGGAG,HDR_CCTGAAGAG -c 137 -cg /Users/mingmingcao/Desktop/scRNAseq/scHBB/scHBB/32Clonal/1_15_23_HSPC_RNP1_HBB_RNA_clonal_genotye_32clones/fastq_files_for_32_clones/merged/c8.extendedFrags.fastq;

python3 scHBB_pipeline.py -r1 0 -r2 0 -bc 0 -g /Users/mingmingcao/Desktop/scRNAseq/scHBB/data/reference/HBB_sc_cDNA_final_cell_bc_202301.fa -t SCD_CCTGTGGAG,HBD_CCTGAGGAG,HDR_CCTGAAGAG -c 137 -cg /Users/mingmingcao/Desktop/scRNAseq/scHBB/scHBB/32Clonal/1_15_23_HSPC_RNP1_HBB_RNA_clonal_genotye_32clones/fastq_files_for_32_clones/merged/c44.extendedFrags.fastq;

python3 scHBB_pipeline.py -r1 0 -r2 0 -bc 0 -g /Users/mingmingcao/Desktop/scRNAseq/scHBB/data/reference/HBB_sc_cDNA_final_cell_bc_202301.fa -t SCD_CCTGTGGAG,HBD_CCTGAGGAG,HDR_CCTGAAGAG -c 137 -cg /Users/mingmingcao/Desktop/scRNAseq/scHBB/scHBB/32Clonal/1_15_23_HSPC_RNP1_HBB_RNA_clonal_genotye_32clones/fastq_files_for_32_clones/merged/c34.extendedFrags.fastq;

python3 scHBB_pipeline.py -r1 0 -r2 0 -bc 0 -g /Users/mingmingcao/Desktop/scRNAseq/scHBB/data/reference/HBB_sc_cDNA_final_cell_bc_202301.fa -t SCD_CCTGTGGAG,HBD_CCTGAGGAG,HDR_CCTGAAGAG -c 137 -cg /Users/mingmingcao/Desktop/scRNAseq/scHBB/scHBB/32Clonal/1_15_23_HSPC_RNP1_HBB_RNA_clonal_genotye_32clones/fastq_files_for_32_clones/merged/c47.extendedFrags.fastq;

python3 scHBB_pipeline.py -r1 0 -r2 0 -bc 0 -g /Users/mingmingcao/Desktop/scRNAseq/scHBB/data/reference/HBB_sc_cDNA_final_cell_bc_202301.fa -t SCD_CCTGTGGAG,HBD_CCTGAGGAG,HDR_CCTGAAGAG -c 137 -cg /Users/mingmingcao/Desktop/scRNAseq/scHBB/scHBB/32Clonal/1_15_23_HSPC_RNP1_HBB_RNA_clonal_genotye_32clones/fastq_files_for_32_clones/merged/c15.extendedFrags.fastq;

python3 scHBB_pipeline.py -r1 0 -r2 0 -bc 0 -g /Users/mingmingcao/Desktop/scRNAseq/scHBB/data/reference/HBB_sc_cDNA_final_cell_bc_202301.fa -t SCD_CCTGTGGAG,HBD_CCTGAGGAG,HDR_CCTGAAGAG -c 137 -cg /Users/mingmingcao/Desktop/scRNAseq/scHBB/scHBB/32Clonal/1_15_23_HSPC_RNP1_HBB_RNA_clonal_genotye_32clones/fastq_files_for_32_clones/merged/c50.extendedFrags.fastq;



```



##### Note20230208

```shell
# High
python3 scHBB_pipeline.py -r1 /Users/mingmingcao/Desktop/scRNAseq/scHBB/scHBB/RNP_T3_high/scHBB-RNP-T3_S1_L001_R1_001.fastq -r2 /Users/mingmingcao/Desktop/scRNAseq/scHBB/scHBB/RNP_T3_high/scHBB-RNP-T3_S1_L001_R2_001.fastq -bc /Users/mingmingcao/Desktop/scRNAseq/scHBB/scHBB/7_samples_transcriptome/scHBB_RNP3_BCs.csv -g /Users/mingmingcao/Desktop/scRNAseq/scHBB/data/reference/HBB_sc_cDNA_final_cell_bc_202301.fa -t SCD_CCTGTGGAG,HBD_CCTGAGGAG,HDR_CCTGAAGAG -c 137

# Medium
python3 scHBB_pipeline.py -r1 /Users/mingmingcao/Desktop/scRNAseq/scHBB/1_18_23_higher_read_scRNA_HBB_genotype_data/scHBB_RNP_T3_S5_L001_R1_001.fastq -r2 /Users/mingmingcao/Desktop/scRNAseq/scHBB/1_18_23_higher_read_scRNA_HBB_genotype_data/scHBB_RNP_T3_S5_L001_R2_001.fastq -bc /Users/mingmingcao/Desktop/scRNAseq/scHBB/scHBB/7_samples_transcriptome/scHBB_RNP3_BCs.csv -g /Users/mingmingcao/Desktop/scRNAseq/scHBB/data/reference/HBB_sc_cDNA_final_cell_bc_202301.fa -t SCD_CCTGTGGAG,HBD_CCTGAGGAG,HDR_CCTGAAGAG -c 137

# Low
python3 scHBB_pipeline.py -r1 /Users/mingmingcao/Desktop/scRNAseq/scHBB/scHBB/7_samples/low_put_test_data/scHBB-RNP-T3_S5_L001_R1_001.fastq -r2 /Users/mingmingcao/Desktop/scRNAseq/scHBB/scHBB/7_samples/low_put_test_data/scHBB-RNP-T3_S5_L001_R2_001.fastq -bc /Users/mingmingcao/Desktop/scRNAseq/scHBB/scHBB/7_samples_transcriptome/scHBB_RNP3_BCs.csv -g /Users/mingmingcao/Desktop/scRNAseq/scHBB/data/reference/HBB_sc_cDNA_final_cell_bc_202301.fa -t SCD_CCTGTGGAG,HBD_CCTGAGGAG,HDR_CCTGAAGAG -c 137


# The other 6 samples
python3 scHBB_pipeline.py -r1 /Users/mingmingcao/Desktop/scRNAseq/scHBB/scHBB/7_samples/1_18_23_higher_read_scRNA_HBB_genotype_data/scHBB_RNP_T1_S1_L001_R1_001.fastq -r2 /Users/mingmingcao/Desktop/scRNAseq/scHBB/scHBB/7_samples/1_18_23_higher_read_scRNA_HBB_genotype_data/scHBB_RNP_T1_S1_L001_R2_001.fastq -bc /Users/mingmingcao/Desktop/scRNAseq/scHBB/scHBB/7_samples_transcriptome/BCs/scHBB_RNP1_BCs.csv -g /Users/mingmingcao/Desktop/scRNAseq/scHBB/data/reference/HBB_sc_cDNA_final_cell_bc_202301.fa -t SCD_CCTGTGGAG,HBD_CCTGAGGAG,HDR_CCTGAAGAG -c 137;

python3 scHBB_pipeline.py -r1 /Users/mingmingcao/Desktop/scRNAseq/scHBB/scHBB/7_samples/1_18_23_higher_read_scRNA_HBB_genotype_data/scHBB_RNP_T2_S4_L001_R1_001.fastq -r2 /Users/mingmingcao/Desktop/scRNAseq/scHBB/scHBB/7_samples/1_18_23_higher_read_scRNA_HBB_genotype_data/scHBB_RNP_T2_S4_L001_R2_001.fastq -bc /Users/mingmingcao/Desktop/scRNAseq/scHBB/scHBB/7_samples_transcriptome/BCs/scHBB_RNP2_BCs.csv -g /Users/mingmingcao/Desktop/scRNAseq/scHBB/data/reference/HBB_sc_cDNA_final_cell_bc_202301.fa -t SCD_CCTGTGGAG,HBD_CCTGAGGAG,HDR_CCTGAAGAG -c 137;

python3 scHBB_pipeline.py -r1 /Users/mingmingcao/Desktop/scRNAseq/scHBB/scHBB/7_samples/1_18_23_higher_read_scRNA_HBB_genotype_data/scHBB_RD_T1_S2_L001_R1_001.fastq -r2 /Users/mingmingcao/Desktop/scRNAseq/scHBB/scHBB/7_samples/1_18_23_higher_read_scRNA_HBB_genotype_data/scHBB_RD_T1_S2_L001_R2_001.fastq -bc /Users/mingmingcao/Desktop/scRNAseq/scHBB/scHBB/7_samples_transcriptome/BCs/scHBB_RD1_BCs.csv -g /Users/mingmingcao/Desktop/scRNAseq/scHBB/data/reference/HBB_sc_cDNA_final_cell_bc_202301.fa -t SCD_CCTGTGGAG,HBD_CCTGAGGAG,HDR_CCTGAAGAG -c 137;

python3 scHBB_pipeline.py -r1 /Users/mingmingcao/Desktop/scRNAseq/scHBB/scHBB/7_samples/1_18_23_higher_read_scRNA_HBB_genotype_data/scHBB_RD_T3_S6_L001_R1_001.fastq -r2 /Users/mingmingcao/Desktop/scRNAseq/scHBB/scHBB/7_samples/1_18_23_higher_read_scRNA_HBB_genotype_data/scHBB_RD_T3_S6_L001_R2_001.fastq -bc /Users/mingmingcao/Desktop/scRNAseq/scHBB/scHBB/7_samples_transcriptome/BCs/scHBB_RD3_BCs.csv -g /Users/mingmingcao/Desktop/scRNAseq/scHBB/data/reference/HBB_sc_cDNA_final_cell_bc_202301.fa -t SCD_CCTGTGGAG,HBD_CCTGAGGAG,HDR_CCTGAAGAG -c 137;

python3 scHBB_pipeline.py -r1 /Users/mingmingcao/Desktop/scRNAseq/scHBB/scHBB/7_samples/1_18_23_higher_read_scRNA_HBB_genotype_data/scHBB_UT_T1_S3_L001_R1_001.fastq -r2 /Users/mingmingcao/Desktop/scRNAseq/scHBB/scHBB/7_samples/1_18_23_higher_read_scRNA_HBB_genotype_data/scHBB_UT_T1_S3_L001_R2_001.fastq -bc /Users/mingmingcao/Desktop/scRNAseq/scHBB/scHBB/7_samples_transcriptome/BCs/scHBB_UT1_BCs.csv -g /Users/mingmingcao/Desktop/scRNAseq/scHBB/data/reference/HBB_sc_cDNA_final_cell_bc_202301.fa -t SCD_CCTGTGGAG,HBD_CCTGAGGAG,HDR_CCTGAAGAG -c 137;

python3 scHBB_pipeline.py -r1 /Users/mingmingcao/Desktop/scRNAseq/scHBB/scHBB/7_samples/1_18_23_higher_read_scRNA_HBB_genotype_data/scHBB_UT_T3_S7_L001_R1_001.fastq -r2 /Users/mingmingcao/Desktop/scRNAseq/scHBB/scHBB/7_samples/1_18_23_higher_read_scRNA_HBB_genotype_data/scHBB_UT_T3_S7_L001_R2_001.fastq -bc /Users/mingmingcao/Desktop/scRNAseq/scHBB/scHBB/7_samples_transcriptome/BCs/scHBB_UT3_BCs.csv -g /Users/mingmingcao/Desktop/scRNAseq/scHBB/data/reference/HBB_sc_cDNA_final_cell_bc_202301.fa -t SCD_CCTGTGGAG,HBD_CCTGAGGAG,HDR_CCTGAAGAG -c 137


```



#### NOTE20230411

##### Testing with different throuputs 

Sampling the reads file.

- From the UMI consolidated reads 
  - Previous data:
    - 1.6 M raw reads -> 90K consolidated reads
    - 22.5 M raw reads -> 5M consolidated reads 
  - Test data sizes
    - For consolidated reads
      - 0.5M, 1M, 2M, 3M, 4M
  - Script
    - scHBB_sampling_reads.py
- Large insertion detection failure
  - What the rate of large insertions/large deletion s 
  - Cutoff reads for large insertions 
- Background HBB cleaning (especailly for RNP T3)

```shell
scHBB_sampling_reads.py /Users/mingmingcao/Desktop/scRNAseq/scHBB/scHBB/RNP_T3_high/scHBB-RNP-T3_S1_L001_R1_001_clusteredRead.fasta
```





#### NOTE20230512 Genotyping for 7 transcriptomes

```shell
# Medium
python3 scHBB_pipeline.py -r1 /Users/mingmingcao/Desktop/scRNAseq/scHBB/scHBB/7_samples/1_18_23_higher_read_scRNA_HBB_genotype_data/scHBB_RNP_T3_S5_L001_R1_001.fastq -r2 /Users/mingmingcao/Desktop/scRNAseq/scHBB/scHBB/7_samples/1_18_23_higher_read_scRNA_HBB_genotype_data/scHBB_RNP_T3_S5_L001_R2_001.fastq -bc /Users/mingmingcao/Desktop/scRNAseq/scHBB/scHBB/7_samples_transcriptome/BCs/scHBB_RNP3_BCs.csv -g /Users/mingmingcao/Desktop/scRNAseq/scHBB/data/reference/HBB_sc_cDNA_final_cell_bc_202301.fa -t SCD_CCTGTGGAG,HBD_CCTGAGGAG,HDR_CCTGAAGAG -c 137 -p RNP_T3_;

python3 scHBB_pipeline.py -r1 /Users/mingmingcao/Desktop/scRNAseq/scHBB/scHBB/7_samples/1_18_23_higher_read_scRNA_HBB_genotype_data/scHBB_RD_T3_S6_L001_R1_001.fastq -r2 /Users/mingmingcao/Desktop/scRNAseq/scHBB/scHBB/7_samples/1_18_23_higher_read_scRNA_HBB_genotype_data/scHBB_RD_T3_S6_L001_R2_001.fastq -bc /Users/mingmingcao/Desktop/scRNAseq/scHBB/scHBB/7_samples_transcriptome/BCs/scHBB_RD3_BCs.csv -g /Users/mingmingcao/Desktop/scRNAseq/scHBB/data/reference/HBB_sc_cDNA_final_cell_bc_202301.fa -t SCD_CCTGTGGAG,HBD_CCTGAGGAG,HDR_CCTGAAGAG -c 137 -p RD_T3_;


python3 scHBB_pipeline.py -r1 /Users/mingmingcao/Desktop/scRNAseq/scHBB/scHBB/7_samples/1_18_23_higher_read_scRNA_HBB_genotype_data/scHBB_UT_T3_S7_L001_R1_001.fastq -r2 /Users/mingmingcao/Desktop/scRNAseq/scHBB/scHBB/7_samples/1_18_23_higher_read_scRNA_HBB_genotype_data/scHBB_UT_T3_S7_L001_R2_001.fastq -bc /Users/mingmingcao/Desktop/scRNAseq/scHBB/scHBB/7_samples_transcriptome/BCs/scHBB_UT3_BCs.csv -g /Users/mingmingcao/Desktop/scRNAseq/scHBB/data/reference/HBB_sc_cDNA_final_cell_bc_202301.fa -t SCD_CCTGTGGAG,HBD_CCTGAGGAG,HDR_CCTGAAGAG -c 137 -p UT_T3_

python3 scHBB_pipeline.py -r1 /Users/mingmingcao/Desktop/scRNAseq/scHBB/scHBB/7_samples/1_18_23_higher_read_scRNA_HBB_genotype_data/scHBB_RD_T1_S2_L001_R1_001.fastq -r2 /Users/mingmingcao/Desktop/scRNAseq/scHBB/scHBB/7_samples/1_18_23_higher_read_scRNA_HBB_genotype_data/scHBB_RD_T1_S2_L001_R2_001.fastq -bc /Users/mingmingcao/Desktop/scRNAseq/scHBB/scHBB/7_samples_transcriptome/BCs/scHBB_RD1_BCs.csv -g /Users/mingmingcao/Desktop/scRNAseq/scHBB/data/reference/HBB_sc_cDNA_final_cell_bc_202301.fa -t SCD_CCTGTGGAG,HBD_CCTGAGGAG,HDR_CCTGAAGAG -c 137 -p RD_T1_; 

python3 scHBB_pipeline.py -r1 /Users/mingmingcao/Desktop/scRNAseq/scHBB/scHBB/7_samples/1_18_23_higher_read_scRNA_HBB_genotype_data/scHBB_RNP_T1_S1_L001_R1_001.fastq -r2 /Users/mingmingcao/Desktop/scRNAseq/scHBB/scHBB/7_samples/1_18_23_higher_read_scRNA_HBB_genotype_data/scHBB_RNP_T1_S1_L001_R2_001.fastq -bc /Users/mingmingcao/Desktop/scRNAseq/scHBB/scHBB/7_samples_transcriptome/BCs/scHBB_RNP1_BCs.csv -g /Users/mingmingcao/Desktop/scRNAseq/scHBB/data/reference/HBB_sc_cDNA_final_cell_bc_202301.fa -t SCD_CCTGTGGAG,HBD_CCTGAGGAG,HDR_CCTGAAGAG -c 137 -p RNP_T1_; 

python3 scHBB_pipeline.py -r1 /Users/mingmingcao/Desktop/scRNAseq/scHBB/scHBB/7_samples/1_18_23_higher_read_scRNA_HBB_genotype_data/scHBB_UT_T1_S3_L001_R1_001.fastq -r2 /Users/mingmingcao/Desktop/scRNAseq/scHBB/scHBB/7_samples/1_18_23_higher_read_scRNA_HBB_genotype_data/scHBB_UT_T1_S3_L001_R2_001.fastq -bc /Users/mingmingcao/Desktop/scRNAseq/scHBB/scHBB/7_samples_transcriptome/BCs/scHBB_UT1_BCs.csv -g /Users/mingmingcao/Desktop/scRNAseq/scHBB/data/reference/HBB_sc_cDNA_final_cell_bc_202301.fa -t SCD_CCTGTGGAG,HBD_CCTGAGGAG,HDR_CCTGAAGAG -c 137 -p UT_T1_


# 20230921 ONT Long_read
python3 scHBB_pipeline.py -t SCD_CCTGTGGAG,HBD_CCTGAGGAG,HDR_CCTGAAGAG -c 136 -g /Users/mingmingcao/Desktop/scRNAseq/scHBB/data/reference/HBB_scRNA_genotype_reference_RNP.fa -p RNP_T3_  -bc /Users/mingmingcao/Desktop/scRNAseq/scHBB/scHBB/Sample_1st_round_7_samples/Genotyping/BCs/scHBB_RNP3_BCs.csv -lr /Users/mingmingcao/Desktop/scRNAseq/scHBB/scHBB/Sample_1st_round_7_samples/Genotyping/Nanopore/20230913_nanopore_hac_merged_less1000_q10_RNP_s100000.fastq
```



#### NOTE20230530 Task list

Datasets integration 

- Seurat 

  - T1 v
  - T3 v
  - RNP
  - UT

- Comparison

  - T1 - negative controls
  - T3 - The unique cluster changes changes among the integration methods 

  - RNP blockage cluster changes among the integration methods 

- GoT

  - Gene sets: HBB, HBD, HBG1,HBG2, HBE1, HBA1, HBA2, 

    - DEseq2 w/ stats analysis 
      - HBB low -> HBD, HBG, HBE increase. (One/two alleles, diff genotypes)
      - HBB, HBD, HBG, HBE/HBA1, HBA2 (beta/alpha, diff genetypes), UT sample (maybe in each cluster/cell type).
      - Different ratio tracking.
      - HBA aggregate when extra ones. 
      - 4 chains - aggregate in specific PH 
      - Three groups
        - Overall panel 
        - Cluster 12 only
        - W/o cluster 1/9 
      - Subpanels/subfigures for each genotype.
      - In each cluster
        - RNP-treated sample vs UT sample
        - RD-treated sample vs UT sample
    - HBA1 

    - Int_seurat -> seurat_new
      - 9 -> 5, 1->2, 11->10, 2+7 ->3, 4->4, 6->9, 8->6, 3+5->0, 0->1
    - VlnPlot - in each cluster show different genotypes? 
    - In cluster 12
      - Genotypes distribution in cluster 12.
    - In cluster 1/9 pickup the genotyped point to see their parttern. 
    - Alpha -fold prediction for each genotypes, especially with those in cluster 12, cluster 1 and cluster 9
    - Same genotypoes between cluster 6 to others and cluster 1/9 to others. (If they created unique genotypes, if the draw-backs happended randomly or having some commons)
      - If same genotype but in different clusters
        - mutation in other related genes? -> population could help







- Other analysis 
  - Infering trajectories
    - RNA velocity
  - Dealing with conditions
    - Differential gene expression analysis
    - Compositional analysis
    - Pathway analysis 
    - Pertubation modeling
  - Modeling mechansims 
    - Gene regulatory networks
    - Cell-cell communication
  - Deconvolution
    - Bulk deconvolution
  - Chromatin accessibility
    - scATACseq
    - Gene regulatory networks using chromatin accessibility 
  - Spatial omics
  - Surface protein
  - Adaptive immune receptor repertoire 
  - Multimodal intagration
  - Reproducibility





$$X_i = \frac{The \space read \space count \space of \space gene \space X \space in \space cell \space i}{Total \space counts \space of \space cell \space i} \times 10^4$$   (1) 

$$f(x_i) = \ln(x_i + 1)$$   (2) 





```shell
# Medium
python3 scHBB_pipeline.py -r1 /Users/mingmingcao/Desktop/scRNAseq/scHBB/scHBB/7_samples/1_18_23_higher_read_scRNA_HBB_genotype_data/scHBB_RNP_T3_S5_L001_R1_001.fastq -r2 /Users/mingmingcao/Desktop/scRNAseq/scHBB/scHBB/7_samples/1_18_23_higher_read_scRNA_HBB_genotype_data/scHBB_RNP_T3_S5_L001_R2_001.fastq -bc /Users/mingmingcao/Desktop/scRNAseq/scHBB/scHBB/7_samples/data_T3_int_seurat_metadata.csv -g /Users/mingmingcao/Desktop/scRNAseq/scHBB/data/reference/HBB_sc_cDNA_final_cell_bc_202301.fa -t SCD_CCTGTGGAG,HBD_CCTGAGGAG,HDR_CCTGAAGAG -c 137 -p RNP_T3_;

```







#### NOTE20230706

CRISPR chromtin loss

- [Mitigation of chromosome loss in clinical CRISPR-Cas9-engineered T cells - PMC (nih.gov)](https://urldefense.com/v3/__https://www.ncbi.nlm.nih.gov/pmc/articles/PMC10055432/__;!!BuQPrrmRaQ!js4HFiASnarte6war1Y3yQwwFDCrDd53NnQP_ywGzkRFLG9vQre-tyC8xAYgijqWw4CPmmP3cIo4GWb3CRiZdwcCIA$)
- [Frequent Aneuploidy in Primary Human T Cells after CRISPR-Cas9 cleavage - PMC (nih.gov)](https://urldefense.com/v3/__https://www.ncbi.nlm.nih.gov/pmc/articles/PMC7613940/__;!!BuQPrrmRaQ!js4HFiASnarte6war1Y3yQwwFDCrDd53NnQP_ywGzkRFLG9vQre-tyC8xAYgijqWw4CPmmP3cIo4GWb3CRiuKNk12Q$)





- DEG in HDR and NHEJ genes.

![image-20230706181339042](/Users/mingmingcao/Library/Application Support/typora-user-images/image-20230706181339042.png)





#### References 

Cell markers

Fig2a
[Precise Gene Editing Preserves Hematopoietic Stem Cell Function following Transient p53-Mediated DNA Damage Response - ScienceDirect](https://www.sciencedirect.com/science/article/pii/S1934590919300712?via%3Dihub)

Fig5
[Controlled Cycling and Quiescence Enables Efficient HDR in Engraftment-Enriched Adult Hematopoietic Stem and Progenitor Cells - ScienceDirect](https://www.sciencedirect.com/science/article/pii/S2211124720310822#fig5)

Fig1
[Single-cell profiling of human bone marrow progenitors reveals mechanisms of failing erythropoiesis in Diamond-Blackfan anemia | Science Translational Medicine](https://www.science.org/doi/10.1126/scitranslmed.abf0113?url_ver=Z39.88-2003&rfr_id=ori:rid:crossref.org&rfr_dat=cr_pub  0pubmed)

Fig2
[Purification of Human CD34+CD90+ HSCs Reduces Target Cell Population and Improves Lentiviral Transduction for Gene Therapy - ScienceDirect](https://www.sciencedirect.com/science/article/pii/S2329050120301595?via%3Dihub)







Primitive, HDR types. (HSC vs. Erythroid)
