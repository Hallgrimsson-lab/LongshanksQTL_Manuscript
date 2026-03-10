# GENOME SCAN

# Using allele probabilities - there are too many markers with this data to
# do this with genotype probabilities (see 4.1_genomescan.R)

# GRCm38.p6 build!
# Founder genomes downloaded from:
# browseURL("https://kbroman.org/qtl2/pages/prep_do_data.html") # MMnGM_processed_files.zip

# Clear environment (except for the things that take forever to load)
rm(list = setdiff(ls(), c("cross", "apr", "kinship_loco")))
gc()

wd <- dirname(rstudioapi::getSourceEditorContext()$path); setwd(wd)

# Set Parameters for analysis
LS_input <- "LS2" # Run analysis on longshanks line "LS1" or "LS2"?
size_input <- T # Control for CSize?
nPCs <- "parallel" # Use number of PCs based on 98% "variance" or "parallel" analysis
distance <- "mahala"

# Load CTL scores to include in QTL model
ctl_scores <- read.csv(list.files(pattern = "PHENO_CTL_sizeTRUE_PCparallel_mahala.csv", full.names = T, recursive = T))

# parameters summarized
if(nPCs != "parallel" & nPCs != "variance"){nPCs <- "all"}
parameters <- paste0(LS_input, "_size",size_input, "_PC", nPCs, "_", distance)

# Set up paths
data_path <- paste0(dirname(wd),"/Data/Genetic_data/")
misc_path <- "REPLACE_PATH_HERE" # path to my scripts and functions
results_path <- paste0(wd, "/", parameters, "/")

#### ANALYSIS START ####

library(qtl2)
library(qtl2ggplot)

# Read in cross file (genotype info)
if(!exists("cross")){load(paste0(data_path,"controlfile4qtl2.Rdata"))}

# Read in phenotype scores, generated in 01_LS_DO_syndromephenotyping.R
pheno <- read.csv(paste0(results_path, "/PHENO_", parameters, ".csv"), row.names = 1)

# Read in metadata
covs <- read.csv(paste0(data_path, "covs4qtl2.csv"), row.names = 1)

# Other things...
chr <- c(1:19, "X")
cc_col <- c("#F0E442", "#555555", "#E69F00", "#0072B2", "#56B4E9", "#009E73", "#D55E00", "#CC79A7")
cc_names <- c("A/J", "C57BL/6J", "129S1/SvImJ", "NOD/ShiLtJ", "NZO/HlLtJ", "CAST/EiJ", "PWK/PhJ", "WSB/EiJ")

#####################################################

# CLEAN AND REORDER COVARIATES AND PHENO

cross <- suppressWarnings(cross[rownames(pheno)])
Xcovs <- get_x_covar(cross)

pheno_names <- rownames(pheno)[rownames(pheno) %in% rownames(Xcovs)]
pheno <- pheno[pheno_names,]
pheno <- as.data.frame(x = pheno, row.names = pheno_names)

covs$sex <- NULL

covs <- covs[match(rownames(Xcovs), rownames(covs)),]
pheno[,] <- pheno[match(rownames(Xcovs), rownames(pheno)),]
rownames(pheno) <- rownames(Xcovs)

# Use control scores for conditioning
cov_temp <- data.frame(X = rownames(covs), ngen = covs$ngen, age = covs$age)
covs <- dplyr::left_join(ctl_scores, cov_temp, by = "X")
rownames(covs) <- covs$X
covs <- covs[,-1]
rm(cov_temp, ctl_scores)

#####################################################

# PROBABILITIES 

# impute markers to merge MegaMUGA and GigaMUGA datasets ??
# if (input_probs == "apr"){
#   gmap <- insert_pseudomarkers(cross$gmap, step = 1) #  123982 markers
# } else if (input_probs == "gpr"){
  gmap <- cross$gmap # 123304 markers
# }

# Count # of markers
nmarkers <- 0
chr <- c(1:18, "X")
for(i in chr){
  nmarkers <- nmarkers + ncol(cross$geno[[i]])
}

if(!exists("apr")){ # load in apr
  # GENOTYPE PROBABILITIES
  if(!file.exists(paste0(data_path, "gpr_n1244.rds"))){
    cat("- calculating genoprobs\n")
    gpr <- calc_genoprob(cross, gmap, error_prob = 0.002, cores = 0)
    saveRDS(gpr, "gpr_n1244.rds")
  } else if(!file.exists(paste0(data_path,"apr_n1244.rds"))){
    cat("- reading genoprobs\n")
    gpr <- readRDS(paste0(data_path,"gpr_n1244.rds"))
  }
  
  # ALLELE PROBABILITIES
  if(!file.exists(paste0(data_path,"apr_n1244.rds"))){
    cat("- calculating alleleprobs\n")
    rm(cross);gc()
    apr <- genoprob_to_alleleprob(gpr)
    saveRDS(apr, paste0(data_path,"apr_n1244.rds"))
    rm(gpr)
    gc()
  } else {
    cat("- reading alleleprobs\n")
    apr <- readRDS(paste0(data_path,"apr_n1244.rds"))
  }
}

# KINSHIP MATRIX: proportion of shared alleles

# Calculate kinship using LOCO method
if(!file.exists(paste0(data_path, "kinship_loco_n1244.Rds"))){
  cat("- calculating kinship (loco)\n")
  kinship_loco <- calc_kinship(apr, "loco")
  saveRDS(kinship_loco, paste0(data_path, "kinship_loco_n1244.Rds"))
} else if (!exists("kinship_loco")){
  cat("- reading kinship (loco)\n")
  kinship_loco <- readRDS(paste0(data_path, "kinship_loco_n1244.Rds"))
}

# # Saved data for mdsc 402 students
# save(apr, cross, kinship_loco, file = "~/Downloads/Data4qtl2_2026Feb02.Rdata")

# kinship_all <- calc_kinship(apr,"overall")

#####################################################

# GENOME SCAN

time <- Sys.time()
cat("- Scanning genome\n")

# assign("scan1_pg.cpp", "/home/kristen/R/qtl2_0.36/qtl2/src/KT_scan1_pg.cpp", envir = as.environment("package:qtl2"))

out <- scan1(genoprobs = apr, # Because we have a low sample size, use apr to prioritize power
             pheno = pheno,
             kinship = kinship_loco, 
             addcovar = covs,
             Xcovar = Xcovs, # Katz: you don't need sex as an X covariate because sex is in the additive covariate df
             model = "normal", # normal = least squares (a linear regression model), binary = logistic regression
             cores = 0
             )

cat("-- time elapsed:", round(Sys.time() - time, digits = 2), "\n"); rm(time)
saveRDS(out, paste0(results_path, "genomescan_", parameters, ".Rds"))
out <- readRDS(paste0(results_path, "/genomescan_", parameters, ".Rds"))

hsq <- attributes(out)$hsq; print(hsq) # per chromo
# Permutation testing (1000 perms)

if(!file.exists(paste0(data_path, "permutation1000.Rds"))){
  cat("- scrambling phenotypes (1000 permutations)\n")
  Sys.time()
  gc()
  operm <- scan1perm(apr, pheno, kinship_loco, Xcovar=Xcovs, n_perm=1000,
                   perm_Xsp=TRUE, chr_lengths=chr_lengths(gmap), cores = 5)

  saveRDS(operm, file = paste0(data_path, "permutation1000.Rds"))
  Sys.time()
} else {
  cat("- loading in permutation test\n")
  operm <- readRDS(paste0(data_path, "permutation1000.Rds"))
}

# saveRDS(operm, file = "~/Downloads/RAS_QTLpermutation.rds")

summary(operm)
alpha <- summary(operm)$A
alpha_low <- summary(operm, alpha = 0.2)$A

# Manhattan-ish plot
# pdf(paste0(results_path, "genomescan_", parameters, ".pdf"), width = 8, height = 4)
# plot(out, gmap, lodcolumn=1, col="#053061", lwd = 1, ylim = c(0, max(out)*1.1))
# add_threshold(gmap, alpha, col = "#BA2833")
# add_threshold(gmap, alpha_low, col = "violetred", lty=3)
# dev.off()
# 
# Identify peaks and calculate lod support intervals using 1.5 drop
peaks <- find_peaks(out, gmap, threshold=alpha_low, peakdrop = 1, drop = 1)
peaks$marker <- rownames(out)[match(peaks$lod, out)]

#####################################################################################

# Test independence of peaks - conditional analysis

source(paste0(misc_path, "qtl2ggplot_wrapper.R"))

if(any(duplicated(peaks$chr))){
  cat("Conditional analysis on multipeak chromosomes\n")
  source("03_conditionalanalysis.R")
  peaks <- peaks_new; rm(peaks_new)
} else {
  cat("No multipeak chromosomes\n")
  peaks$CA_merged <- NA
}

#####################################################################################

# ASSOCIATION MAPPING

if(nrow(peaks) != 0){
  cat("Mapping peaks")
  source("04_associationmapping.R")
} else {stop("No peaks to map")}

colnames(peaks)[5] <- "LOD_score"
GENES_FINAL <- left_join(GENES_FINAL, peaks[, c("LOD_score", "marker")], by = "LOD_score")

# saveRDS(GENES_FINAL, file = paste0(output_folder, "/LS2_finalresults.Rds"))
# mapped_genes <- readRDS(paste0("~/Documents/RESULTS/LS1_sizeTRUE_PCparallel_mahala/LS1_finalresults.Rds"))



