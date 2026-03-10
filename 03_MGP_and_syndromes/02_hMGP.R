### Human MGP with Sex Test
# KT modified from Cassidy Da Silva (modified from the Human MGP developed by Hanne Hoskens)

rm(list = ls())

LS_input <- "LS"

wd <- dirname(rstudioapi::getSourceEditorContext()$path)
setwd(wd)

# Set up paths
data_path <- paste0(dirname(wd),"/Data/")
misc_path <- "REPLACE_PATH_HERE" # path to my scripts and functions
storage4 <- "REPLACE_PATH_HERE"
  
# read gene data from 01_data_prep.R
go_info <- read.csv(paste0(data_path, "REPLACE_PATH_HERE"))[,-1]

library(devtools)
library(rgl)
library(dbplyr)
library(Rvcg)
library(Morpho)
library(geomorph)
library(plinkFile)
library(RSQLite)
library(biomaRt)
library(biomartr)
library(GenomicFeatures)
library(org.Hs.eg.db)

# Arguments for function

pheno <- read.csv(paste0(data_path, "REPLACE_PATH_HEREv"), row.names = 1)
bfile <- paste0(storage4, "REPLACE_PATH_HERE")
analysis <- LS_input
plink_path <- "REPLACE_PATH_HERE"
cov <- read.csv(paste0(data_path, "REPLACE_PATH_HERE"), row.names= 1)

pca_files <- list.files(path = paste0(data_path, "Human_data"), pattern = "pca")

for (i in 1:length(pca_files)){
  assign(gsub(".csv", "", pca_files[i]), read.csv(paste0(data_path, "REPLACE_PATH_HERE/", pca_files[i]), row.names = 1))
}

pls_axis = 1
nperm = 999
snp_window = 1e3
ld_t = 0.2


# hMGP <- function(go_info, pheno, bfile, analysis, bfile, plink_path, pls_axis = 1, nperm = 999, snp_window = 1e3, ld_t = 0.2, sex_test = TRUE, sex_hist = TRUE) {
  
  # Load genotype data
  geno_full_bim <- readBIM(bfile)
  geno_full_fam <-  readFAM(bfile)
  
  # Find SNPs in the window
  # Create empty matrix for SNPs
  seq_indexes <- matrix(nrow = 1, ncol = 3)
  # Name
  colnames(seq_indexes) <- c('hgnc_symbol', 'vid', 'bps')
  for(j in 1:nrow(go_info)){
    # Select markers within the gene window
    tmp_markers <- geno_full_bim %>% 
      filter(chr == go_info$chromosome_name[j]) %>%
      filter(bps > (go_info$transcript_start[j] - snp_window)) %>%
      filter(bps < (go_info$transcript_end[j] + snp_window)) %>%
      dplyr::select(vid, bps) %>%
      mutate(hgnc_symbol = go_info$hgnc_symbol[j], .before = vid)
    # Bind
    seq_indexes <- rbind(seq_indexes, tmp_markers)
  }
  # Remove blank first row
  seq_indexes <- seq_indexes[-1,]
  
  # Reduce Geno in Plink
  # Create tmp folder
  if (!file.exists("tmp")) {
    dir.create("tmp")
  }
  # Path
  tmp_path <- paste0(getwd(), "/tmp/")
  # List files
  tmp_files <- list.files("tmp", full.names = TRUE)
  # Make sure to start from empty file
  unlink(tmp_files)
  
  # Temporarily export SNPs to keep
  tmp <- seq_indexes$vid
  write.csv(tmp, file = "tmp/tmp_snp_list.txt", row.names = F, quote = F)
  # Run PLINK in R
  # Extract SNPs
  system2(plink_path, args = paste(" --bfile ", bfile, " --extract ", tmp_path, "tmp_snp_list.txt --make-bed --out ", tmp_path, "tmp_geno", sep = ""))
  # LD pruning
  system2(plink_path, args = paste(" --bfile ", tmp_path, "tmp_geno --indep-pairwise 50 5 ", ld_t, " --out ", tmp_path, "tmp_geno", sep = ""))
  system2(plink_path, args = paste(" --bfile ", tmp_path, "tmp_geno --extract ", tmp_path, "tmp_geno.prune.in --make-bed --out ", tmp_path, "tmp_geno_pruned", sep = ""))
  # Import populated geno files
  geno_bim <- readBIM("tmp/tmp_geno_pruned")
  geno_fam <-  readFAM("tmp/tmp_geno_pruned")
  geno_bed <- readBED("tmp/tmp_geno_pruned")
  
  # Extract only available SNPs from genotype file
  snps <- left_join(geno_bim, seq_indexes, by = c("vid", "bps")) %>% dplyr::select(hgnc_symbol, vid, bps)
  # Only keep individuals that have both genotype and phenotype information
  geno_bed <- geno_bed[match(cov$Subject_ID, geno_fam$iid),]
  geno_fam <- geno_fam[match(cov$Subject_ID, geno_fam$iid),]
  # Check
  all(geno_fam$iid == cov$Subject_ID)
  all(rownames(geno_bed) == cov$Subject_ID)
  # Extract number of SNPs and individuals
  n_snps <- ncol(geno_bed)
  n_indiv <- nrow(geno_bed)
  # Replace missing values with the major genotype
  for (j in 1:n_snps) {
    tmp <- table(geno_bed[,j])
    geno_bed[is.na(geno_bed[,j]), j] <- as.numeric(names(tmp)[tmp == max(tmp)])
  }
  # Get Composite Score 
  # PCA per gene
  genes <- unique(snps$hgnc_symbol)
  n_gen <- length(genes)
  # Create empty matrix for PCA
  geno_pca <- matrix(nrow = n_indiv, ncol = n_gen)
  geno_pca_std <- matrix(nrow = 1, ncol = n_gen)
  # Label
  rownames(geno_pca) <- geno_fam$iid
  colnames(geno_pca) <- genes
  colnames(geno_pca_std) <- genes
  # Conduct a PCA for each gene and extract the first PC axis
  for (j in 1:n_gen) {
    tmp_pca <- princomp(geno_bed[,snps$hgnc_symbol == genes[j]])
    geno_pca[,j] <- tmp_pca$scores[,1]
    geno_pca_std[j] <- tmp_pca$sdev[1]
  }
  
  # Create folder for results
  if (!file.exists("Results")) {
    dir.create("Results")
  }
  if (!file.exists(paste0("Results/MGP_", toupper(analysis)))) {
    dir.create(paste0("Results/MGP_", toupper(analysis)))
  }
  # Export
  write.csv(geno_pca, paste0("Results/MGP_", toupper(analysis), "/geno_scores.csv"))
  write.csv(snps, paste0("Results/MGP_", toupper(analysis), "/snp_info.csv"))
  
  # Check
  all(rownames(pheno) == cov$Image_Name)
  # Label pheno data
  rownames(pheno) <- cov$Subject_ID
  
  # PLS
  # Gene composite scores
  X <- geno_pca
  # Corresponding phenotype data
  Y <- pheno
  # Standardize data (divide by standard deviation)
  std_X <- X
  for (j in 1:dim(std_X)[2]) { std_X[,j] <- std_X[,j]/geno_pca_std[j] }
  std_Y <- Y
  # KT: ensure thta pca_eigstd is a vector
  pca_eigstd <- as.numeric(pca_eigstd$x)
  for (j in 1:dim(std_Y)[2]) { std_Y[,j] = std_Y[,j]/pca_eigstd[j] }
  
  # Two block PLS
  assign(paste0(LS_input, "_pls"), two.b.pls(std_X, std_Y, iter = nperm, print.progress = TRUE, seed = 1))
  
  # Save pls object
  saveRDS(get0(paste0(LS_input, "_pls")), file = paste0("Results/MGP_", toupper(analysis), "/pls.rds"))
  
  print(LS_pls$P.value)
  
