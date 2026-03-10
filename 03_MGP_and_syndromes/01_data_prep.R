# Using data from Cassidy in Storage4

rm(list = ls())

wd <- dirname(rstudioapi::getSourceEditorContext()$path)
setwd(wd)

storage4 <- "REPLACE_PATH_HERE"

library(Morpho)
library(geomorph)
library(abind)
library(PCAtools)
library(devtools)
library(dplyr)

# Load David's scripts
if (!requireNamespace("Jovid", quietly = TRUE)) {
  install_github("https://github.com/J0vid/Jovid")}; library(Jovid)

# Load atlas materials
source("REPLACE_PATH_HERE")

# Set up paths
data_path <- paste0(dirname(wd),"/Data/")
misc_path <- "REPLACE_PATH_HERE" # path to my scripts and functions

# Load data
lms <- readRDS(paste0(storage4, "REPLACE_PATH_HERE"))
covs <- read.csv(paste0(storage4, "REPLACE_PATH_HERE"))
# Import genotype .fam file
fam <- read.table(paste0(storage4, "REPLACE_PATH_HERE"))

# Cross reference covariate data with shape and genotype data
cov <- covs %>%
  # filter(Subject_ID %in% fam$V1) %>%
  filter(Image_Name %in% dimnames(lms)[[3]]) %>%
  filter(!is.na(Height_Cm)) %>%
  filter(!is.na(Weight_Kg)) %>%
  # mutate(BMI = Weight_Kg/((Height_Cm/100)^2)) %>%
  # dplyr::select(Subject_ID, Image_Name, Sex, Age, Height_Cm, Weight_Kg, BMI, Syndrome, Race_FB, Misc_Notes)
  dplyr::select(Subject_ID, Image_Name, Sex, Age, Height_Cm, Weight_Kg, Syndrome, Race_FB, Ethnicity, Misc_Notes, Camera)

# Ages and race to match 3DFN dataset
cov <- cov[cov$Age >=3 & cov$Age <=40 & cov$Race_FB == "White" & cov$Ethnicity == "Not Hispanic/Latino",]

# Only take syndromes with >=3 individuals
syndrome_f <- table(cov$Syndrome)
syndrome_f <- syndrome_f[syndrome_f >= 5]
cov <- cov[cov$Syndrome %in% names(syndrome_f),]

# Store the syndrome names that we are testing
syndromes <- unique(cov$Syndrome); rm(syndrome_f)

# Filter shape data
shapes <- lms[,,dimnames(lms)[[3]] %in% cov$Image_Name]; rm(covs)

# Check order of samples
if(!all(dimnames(shapes)[[3]] == cov$Image.ID)){
  stop("Error in data filtering")}

#### Alignment #### below is mostly cassidy's code

# Extract dense landmark dataset
dense_reference <- data.frame(t(atlas$vb)[,-4])
# Join the atlas
shapes_with_atlas <- abind(dense_reference, shapes)
# Align registered shapes
aligned <- procSym(shapes_with_atlas, pcAlign = FALSE)
# Extract shapes (excluding the atlas)
aligned_shapes <- aligned$rotated[,,-1]
# Calculate mean shape
mshape <- mshape(aligned_shapes)
# Add centroid sizes to covariate data
cov <- cov %>%
  mutate(CS = aligned$size[-1])
# Calculate mean centroid size
mean_CS <- mean(cov$CS)
# Convert to a two-dimensional data frame
aligned_shapes_2d <- two.d.array(aligned_shapes)

#### PCA ####

# Conduct pca
pca <- prcomp(aligned_shapes_2d)

# Summarize the pca
summary_pca <- summary(pca)$importance
# Extract cumulative variation
cumulative <- summary_pca[3,]
# Variance method (98%)
threshold_98 <- length(cumulative[cumulative <= 0.98]) + 1

# # Parallel analysis - ONLY RUN MANUALLY
# rm(shapes, aligned_shapes, lms, shapes_with_atlas); gc()
# pca_parallel <- parallelPCA(aligned_shapes_2d, max.rank = threshold_98, transposed = TRUE, niters = 2)
# # Extract threshold
# threshold <- pca_parallel$n; threshold
# # Calculate the variance exlplained
var_parallel <- cumulative[threshold]; var_parallel
#
threshold <- 59
#
# Extract scores
pc_scores <- pca$x[, 1:threshold]

# Separate cov and pc_scores by group
cov_syndromic <- cov[!cov$Subject_ID %in% fam$V1,]
cov <- cov[cov$Subject_ID %in% fam$V1,]
pc_scores_syndromic <- pc_scores[!rownames(pc_scores) %in% cov$Image_Name,]
pc_scores <- pc_scores[rownames(pc_scores) %in% cov$Image_Name,]

# Extract eigen vectors
eigenvect <- pca$rotation[,1:threshold]

# Construct data frame - based only on unaffected individuals
gdf <- data.frame(Sex = as.factor(cov$Sex),
                           Age = cov$Age,
                           Age2 = (cov$Age)^2,
                           Height = cov$Height_Cm,
                           Weight = cov$Weight_Kg,
                           pc_scores)

# Create linear model
lm <- procD.lm(pc_scores ~ Sex + Age + Age2 + Height + Weight, data = gdf)
summary(lm)
# Extract the regression residuals
residuals <- lm$residuals
# Add back the mean shape
corr_shapes <- sweep(residuals, MARGIN = 2, STATS = colMeans(pc_scores), FUN = "+")

# Extract singular values - MUST BE AFTER REMOVING R2
eigensdev <- apply(corr_shapes, 2, sd)

# Save environment for syndromes_vs_LSaxes.R
save(list = ls(), file = paste0(data_path, "PCspace_Wsyndromes.Rdata"))

# # Filter for whom we have genotypes
# cov <- cov[cov$Subject_ID %in% fam$V1,]
# corr_shapes <- corr_shapes[rownames(corr_shapes) %in% cov$Image_Name,]

# Save files
# Covariate data
write.csv(cov, paste0(data_path, "REPLACE_PATH_HERE"))
# Shape data
write.csv(corr_shapes, paste0(data_path, "REPLACE_PATH_HERE"))
# Eigenvectors
write.csv(eigenvect, paste0(data_path, "REPLACE_PATH_HERE"))
# Standard deviations
write.csv(eigensdev, paste0(data_path, "REPLACE_PATH_HERE"))
# Mean shape
write.csv(mshape, paste0(data_path, "REPLACE_PATH_HERE"))
# Mean CS
write.csv(mean_CS, paste0(data_path, "REPLACE_PATH_HERE"))

# ################################################################################
# 
# PULLING GENES #
# generates "go_info.csv"

# bring in genome tools
library(RSQLite)
library(biomaRt)
library(GenomicFeatures)
library(org.Hs.eg.db)
library(biomartr)

# candidate genes from literature search of QTL genes

go_pull <- data.frame(
  candidate_gene = c("Arl4c", "Cftr", "Rhoc", "Papss1", "Cry1", "Grid1", "Edil3", "E2f1", "Ahcy", "Pdgfrl", "Sh3bgrl"))

gene_info = go_pull %>%
  distinct(candidate_gene) %>%
  mutate(ensembl_gene_id = NA, chromosome_name = NA, transcript_start = NA, transcript_end = NA) %>%
  dplyr::rename(hgnc_symbol = candidate_gene)

gene_info$hgnc_symbol <- toupper(gene_info$hgnc_symbol)

# set up database
ensembl <- useEnsembl(biomart = "ensembl", dataset = "hsapiens_gene_ensembl", GRCh = 37)

# ensembl = biomaRt::useDataset(dataset = "hsapiens_gene_ensembl",
#                               mart    = useMart("ENSEMBL_MART_ENSEMBL",
#                               host    = "https://www.ensembl.org"))

symbol2info = biomaRt::getBM(attributes = c('hgnc_symbol','chromosome_name','transcript_start', 'transcript_end', 'ensembl_gene_id'),
                    mart = ensembl,
                    filters = 'hgnc_symbol',
                    values = gene_info$hgnc_symbol)

# Fix chromosome names
if(length(grep(symbol2info$chromosome_name, pattern = "CHR")) > 0) symbol2info = symbol2info[-grep(symbol2info$chromosome_name, pattern = "CHR"),]
if(length(grep(symbol2info$chromosome_name, pattern = "HG")) > 0) symbol2info = symbol2info[-grep(symbol2info$chromosome_name, pattern = "HG"),]

# Calculate transcript size
symbol2info = symbol2info %>%
  mutate(transcript_size = abs(transcript_start - transcript_end))
# Select start and end that maximizes transcript size
for(i in 1:length(unique(symbol2info$ensembl_gene_id))){
  # Select gene
  gene = unique(symbol2info$ensembl_gene_id)[i]
  gene_name = unique(symbol2info$hgnc_symbol[symbol2info$ensembl_gene_id == gene])
  # For each unique gene, extract info for the longest transcript
  tmp_transcript = symbol2info %>%
    filter(ensembl_gene_id == gene) %>%
    filter(transcript_size == max(transcript_size))
  # Rename the X chromosome if necessary
  if (tmp_transcript$chromosome_name == "X"){ tmp_transcript$chromosome_name = "23" }
  # Join
  gene_info[gene_info$hgnc_symbol == gene_name, 2:5] = tmp_transcript[,1:4]
  gene_info$ensembl_gene_id <- gene
}

# gene_info$ensembl_gene_id <- unique(symbol2info$hgnc_symbol)
#
# go_info <- gene_info %>%
#   dplyr::rename(GO = hgnc_symbol) %>%
#   mutate(ensembl_gene_id = NA)
#
# go_info

# Remove NAs
gene_info = na.omit(gene_info)
#
#
# # Join with GO data
# go_pull = left_join(go_pull, gene_info, by = c('hgnc_symbol'))
# # Remove NAs
# go_pull = na.omit(go_pull)
#
# # Reorder
# go_pull = go_pull %>% dplyr::select(-2, everything(), 2)

#### Save ####
write.csv(gene_info, paste0(data_path, "REPLACE_PATH_HERE"))

