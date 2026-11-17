# Metatranscriptomics- analysis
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


## Dataset and Experimental Design

The analysis used four paired-end metatranscriptomic samples from NCBI BioProject PRJNA1293448.

- **Control:** Two Aos samples (72 hours).
- **Treatment:** Two Aos + Pco + Mmu samples (72 hours).

Differential expression analysis was performed to compare microbial gene expression between the two conditions.


## Bioinformatics Workflow

The metatranscriptomic analysis was performed using the following workflow:
1. **Data Download:** fastq-dump was used to download the raw sequencing data from the NCBI SRA.
2. **Quality Control:** FastQC was used to assess the quality of raw sequencing reads.
3. **Quality Trimming:** Trimmomatic was used for adapter removal and quality trimming.
4. **rRNA Removal:** SortMeRNA was used to filter Ribosomal RNA reads using the default database to enrich messenger RNA reads for downstream analysis.
5. **De novo Assembly:** MEGAHIT was used to assemble non-rRNA READS into contigs for each sample.
6. **ORF Prediction:** Prodigal was used to predict protein-coding sequences.
7. **Functional Annotation:** DIAMOND was used for protein similarity searches against the UniProt database.
8. **Transcript Quantification:** Salmon was used to quantify transcript abundance.
9. **Count Matrix Generation and Filtering:** tximport (R) and DESeq2 was used to combine the Salmon quantification results from all samples into a gene-level count matrix 
and remove genes with very low read counts before differential expression analysis.
10. **Functional Enrichment:** GO and KEGG enrichment analyses were performed to investigate biological functions and metabolic pathways.



## Repository Structure

```text
├── data/                   # Sample metadata and count matrices
├── scripts/                # Upstream shell scripts and downstream R analysis scripts
├── results/                # Differential expression tables, functional annotations, and figures
└── pipeline_overview.md    # Detailed step-by-step pipeline documentation
```





