#Load tximport
library(tximport)

#Define sample names
sample_names <- c("SRR37808534","SRR37808535","SRR37808538","SRR37808539")
#Define the main directory
dir <- "/home/CommonFolderToShare/metatranscriptomics"

#paths to quant.sf files 
files <- file.path(
   dir,
   paste0(sample_names,"_salmon_quant"),"quant.sf"

)

names(files) <- sample_names

# import salmon results i 
txi <- tximport::tximport(
  files,
  type = "salmon",
  txOut = TRUE 
)
# isolating counts and TPMS 
gene_counts <- txi$counts
gene_tpm <- txi$abundance 


write.csv(gene_counts,"Transcript_count_matrixi_c.csv")
write.csv(gene_tpm, "transcript_tpm_c.csv")


