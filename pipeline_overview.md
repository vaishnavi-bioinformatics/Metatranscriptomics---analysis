# Metatranscriptomics Analysis

## Workflow

```mermaid
flowchart TD
    A["Raw paired-end FASTQ files"] --> B["Initial QC - FastQC"]
    B --> C["Trimming - Trimmomatic"]
    C --> D["rRNA removal - SortMeRNA"]
    D --> E["Post-filtering QC - FastQC"]
    E --> F["Assembly - MEGAHIT"]
    F --> G["ORF prediction - Prodigal"]
    G --> H["Functional annotation - DIAMOND"]
    G --> I["Quantification - Salmon"]
    I --> J["Differential expression - DESeq2"]
    H --> K["Biological interpretation"]
    J --> K
```
