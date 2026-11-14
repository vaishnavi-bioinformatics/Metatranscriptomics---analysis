#!/bin/bash

# ==============================================================================
# 1. Per-sample Download, QC, Trimming, rRNA Removal, Assembly & Gene Prediction
# ==============================================================================
for i in SRR37808534 SRR37808535 SRR37808538 SRR37808539
do
    echo "Processing ${i}"

    # Step 1: Data Downloading
    sratoolkit.3.2.1-alma_linux64/bin/fastq-dump --split-files --gzip "${i}"

    # Step 2: Quality Control
    fastqc "${i}_1.fastq.gz" "${i}_2.fastq.gz"

    # Step 3: Adapter Removal and Quality Trimming
    java -jar trimmomatic-0.39.jar PE -threads 8 \
        "${i}_1.fastq.gz" \
        "${i}_2.fastq.gz" \
        "${i}_1_1P.fastq.gz" \
        "${i}_1_1U.fastq.gz" \
        "${i}_2_2P.fastq.gz" \
        "${i}_2_2U.fastq.gz" \
        ILLUMINACLIP:nextera_polyG.fa:2:30:10 \
        LEADING:20 TRAILING:20 SLIDINGWINDOW:4:20 MINLEN:50

    # Step 4: rRNA Removal
    ./sortmerna \
        --ref sortmerna_db/smr_v4.3_default_db.fasta \
        --reads "${i}_1_1P.fastq.gz" \
        --reads "${i}_2_2P.fastq.gz" \
        --workdir "${i}_sortmerna" \
        --fastx \
        --paired_in \
        --aligned "${i}_sortmerna/out/rRNA" \
        --other "${i}_sortmerna/out/non_rRNA"

    # Step 5: Transcript Assembly
    megahit \
        --12 "${i}_sortmerna/out/non_rRNA.fq.gz" \
        -o "${i}_megahit"

    # Step 6: Gene Prediction
    mkdir -p "${i}_prodigal"
    prodigal \
        -i "${i}_megahit/final.contigs.fa" \
        -o "${i}_prodigal/${i}.gff" \
        -a "${i}_prodigal/${i}_proteins.faa" \
        -d "${i}_prodigal/${i}_genes.fna" \
        -f gff \
        -p meta

    # Rename Prodigal CDS IDs
    awk -v srr="${i}" '/^>/{sub(/^>/,">"srr"__");}1' \
        "${i}_prodigal/${i}_genes.fna" > "${i}_renamed_genes.fna"
done

# ==============================================================================
# 2. Combine Predicted Genes & Build Salmon Index
# ==============================================================================
cat SRR37808534_renamed_genes.fna \
    SRR37808535_renamed_genes.fna \
    SRR37808538_renamed_genes.fna \
    SRR37808539_renamed_genes.fna > combined_genes.fna

  salmon index \
    -t combined_genes.fna \
    -i combined_genes_salmon_index

# ==============================================================================
# 3. Transcript Quantification & Functional Annotation
# ==============================================================================
for i in SRR37808534 SRR37808535 SRR37808538 SRR37808539
do
    echo "Quantifying and annotating ${i}"

    # Step 9: Salmon Quantification
    salmon quant \
        -i combined_genes_salmon_index \
        -l A \
        -r "${i}_sortmerna/out/non_rRNA.fq.gz" \
        -o "${i}_salmon_quant"

    # Step 12: DIAMOND Functional Annotation
    mkdir -p "${i}_prodigal/diamond"
      blastp \
        --query "${i}_prodigal/${i}_proteins.faa" \
        --db /home/BIB/Databases/diamond/uniprot_sprot.dmnd \
        --out "${i}_prodigal/diamond/${i}_diamond.tsv" \
        --outfmt 6 \
        --evalue 1e-5 \
        --max-target-seqs 1 \
        --threads 8
done
