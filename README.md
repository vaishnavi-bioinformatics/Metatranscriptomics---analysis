# Metatranscriptomics-
metatranscriptomics data analysis pipeline for quality control, rRNA removal, de novo assembly, gene prediction, transcript quantification and functional annotation

##Project Overview - 
This project focuses on metatranscriptomics analysis of microbial communities.The objective of this is to microbial gene expression patterns between control and treatment conditions at 72 hour time point.

Study accession : PRJNA1293448

Analysis approach: paired-end metatranscriptomic sequencing data analysis.


## Dataset Information

- **NCBI BioProject:** PRJNA1293448
- **Data type:** Paired-end metatranscriptomic sequencing
- **Sampling time:** 72 hours

### Sample Information

| Group | Sample ID | Condition |
|---|---|---|
| Control | SRR37808538 | Aos |
| Control | SRR37808539 | Aos |
| Treatment | SRR37808534 | Aos + Pco + Mmu |
| Treatment | SRR37808535 | Aos + Pco + Mmu |


Same substrate: Aos 
Same time point: 72 h 
Two biological replicates per group 
Condition 
Aos, Mmu, 72 h,   Replicate 1 
Aos, Mmu, 72 h,   Replicate 2 
Aos, Pco+Mmu, 72 h, Replicate 1 
Aos, Pco+Mmu, 72 h, Replicate 2 
Only variable is presence of P. copri (Mmu vs Pco+Mmu)

## workflow -

STEP 1: Data Download 

Tool : fastq-dump 

Download the raw sequencing data from the NCBI SRA.

STEP 2: Quality Control -

Tool : FastQC

Assessing the raw sequencing reads, including per base sequence quality,Per tile sequence quality,Per sequence quality scores,Per base sequence content,Per sequence GC content,Per base N content,
Sequence Length Distribution,Sequence Duplication Levels,Overrepresented sequences,Adapter Content.

STEP 3: Quality trimming - 

Tool : Trimmomatic 

removes adapter and low-quality sequences - low quality bases, ambiguous nucleotides and short reads.

STEP 4: rRNA Removal - 

Tool - SortmeRNA 

Filters Ribosomal RNA reads using the default database to enrich messenger RNA reads for downstream analysis.

STEP 5 : Transcript assembly -

Tool - MEGAHIT 

non-rRNA READS are assembled into contigs for each sample.

STEP 6 : Coding sequence prediction (CDS)-

TOOL - PRODIGAL 

identifies protein coding regions in the assembled contigs.

STEP 7: Transcriptome Index Construction

Tool - Salmon index 

Build an index of the assembled transcriptome to enable rapid and efficient 
transcript quantification. 

STEP 8:  Transcript/Gene Expression Quantification 

Tool - Salmon Quant 

To estimate the abundance of transcripts/genes in each sample by measuring how many 
sequencing reads are associated with each transcript. 

STEP 9: Count Matrix Generation and Filtering

Tool -  tximport (R) and DESeq2

To combine the Salmon quantification results from all samples into a gene-level count matrix 
and remove genes with very low read counts before differential expression analysis.





