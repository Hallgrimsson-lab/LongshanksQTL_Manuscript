
# Syndrome-informed phenotyping method
# Generates Mahalanobis cosine similarity scores for DO mice on LS axis

# Controls for csize independently between groups

rm(list = setdiff(ls(), c("atlas_mesh", "atlas_lms"))) # remove everything but atlas to save computation time
wd <- dirname(rstudioapi::getSourceEditorContext()$path); setwd(wd)

# Create plots?
vis_input <- F

library(geomorph)
library(Morpho)
library(dplyr)
library(ggplot2)
library(magick)
library(stringr)
library(abind)

####

# Parameters
LS_input <- "LS2" # Run analysis on longshanks line: "LS1", "LS2", or "CTL"
size_input <- T # Control for CSize?
nPCs <- "parallel" # Use number of PCs based on 98% "variance" or "parallel" analysis
distance <- "mahala" # euclidian or mahalanobis

# Set up paths
data_path <- paste0(dirname(wd),"/Data")
misc_path <- "REPLACE_PATH_HERE" # path to my scripts and functions

# Parameters summarized + checkstop
if(nPCs != "parallel" & nPCs != "variance"){nPCs <- "all"}
parameters <- paste0(LS_input, "_size",size_input, "_PC", nPCs, "_", distance)

if(interactive()){
  cat(paste0("\033[0;32m", "Continue analysis with the following parameters? y/n", "\033[0m\n", parameters, "\n"))
  ans <- readline()
  
  if(ans == "n"){stop("Reset parameters")}
  rm(ans)
}

#### Read tools and data based on above parameters

# Create output folder if it doesn't exist
results_path <- paste0(wd, "/", parameters)
if(!dir.exists(results_path)){dir.create(results_path); cat("- Creating results path\n")}

# Load data, scripts, and functions
if(!exists("atlas_mesh") & !exists("atlas_lms")){source(paste0(misc_path, "/Atlas/Atlas_loading.R"))}

source(paste0(misc_path, "/meshDist_wrapped.R"))
source(paste0(misc_path, "/meshDist_gif_generate.R"))

DO_lms <- readRDS(paste0(data_path, "/DO_lms_cleaned.rds"))
DO_meta <- readRDS(paste0(data_path, "/DO_meta_cleaned.rds"))

LS_lms <- readRDS(paste0(data_path, "/LS_lms_cleaned.rds"))
LS_meta <- readRDS(paste0(data_path, "/LS_meta_cleaned.rds"))

#### ANALYSES ####

# Subset Longshanks data
if(str_detect(LS_input, "\\d+")){
  LS_meta <- LS_meta[LS_meta$group == str_extract(LS_input, "\\d+"),]
} else {
  LS_meta <- LS_meta[LS_meta$group == "C",]}
LS_lms <- LS_lms[,,LS_meta$biosample]

# Get rid of xo females in DO
DO_meta <- DO_meta[-which(DO_meta$sex == "XO_F"),]
DO_meta[is.na(DO_meta$sex),"sex"] <- "F" # X133 does not have sex but it seems to be F
DO_lms <- DO_lms[,, dimnames(DO_lms)[[3]] %in% DO_meta$PipelineIDs_NEW]

# Reset rownames after subsetting
rownames(DO_meta) <- NULL
rownames(LS_meta) <- NULL

# Control for covariates separately...

# # Store dimension info first
# n_do <- dim(DO_lms)[[3]]
# n_ls <- dim(LS_lms)[[3]]
p <- dim(DO_lms)[[1]]
k <- dim(DO_lms)[[2]]
# n <- n_do + n_ls

# bind LM arrays 
lms <- abind::abind(DO_lms, LS_lms)

# GPA the merged landmarks
gpa <- gpagen(lms)

# separate them out again
DO_lms <- gpa$coords[,,DO_meta$PipelineIDs_NEW]
LS_lms <- gpa$coords[,,LS_meta$biosample]

# Take centroid sizes (log transform too)
DO_csize <- log(gpa$Csize[DO_meta$PipelineIDs_NEW])
LS_csize <- log(gpa$Csize[LS_meta$biosample])

# Take midpoint of group means
csize_mean <- (mean(DO_csize) + mean(LS_csize))/2

# Now, we can start to control for covariates separately... Start with DO

# Take mean shape
DO_mshape <- mshape(DO_lms)

gdf <- geomorph.data.frame(
  shape = two.d.array(DO_lms),
  gen = as.numeric(DO_meta$ngen),
  sex = ifelse(DO_meta$sex == "F", 0, 1), # F = 0, M = 1
  age = as.numeric(DO_meta$age),
  size = DO_csize
)

# Variables that I want to predict model, later
genmod <- mean(as.numeric(DO_meta$ngen))
sexmod <- 0.5
agemod <- mean(gdf$age)
sizemod <- csize_mean

if(size_input){
  cat("- Controlling for size\n")
  do.lm <- procD.lm(shape ~ gen + sex + age + size + gen:sex + gen:age + gen:size + age:sex + sex:size + age:size, data = gdf); print(summary(do.lm))
  datamod <- ~(genmod + sexmod + agemod + sizemod + genmod*sexmod + genmod*agemod + genmod*sizemod + agemod*sexmod + sexmod*sizemod + agemod*sizemod)
} else {
  cat("- NOT controlling for size\n")
  do.lm <- procD.lm(shape ~ gen + sex + age + gen:sex + gen:age + age:sex, data = gdf); print(summary(do.lm))
  datamod <- ~(genmod + sexmod + agemod + genmod*sexmod + genmod*agemod + agemod*sexmod)
}

# predict shape based on mod parameters (use as mean)
mat <- model.matrix(datamod)
pred <- mat %*% do.lm$coefficients
pred.lm <- arrayspecs(pred, p, k)[,,1]

rm(list=ls(pattern="mod"))

DO_lms <- array(pred.lm, dim = dim(DO_lms)) + arrayspecs(do.lm$residuals, dim(DO_lms)[1], dim(DO_lms)[2])
cat("-- DO standardized\n")

# Now remove with outliers
outliers <- names(plotOutliers(DO_lms))[1]
DO_meta <- DO_meta[-which(DO_meta$PipelineIDs_NEW == outliers),]
DO_lms <- DO_lms[,,DO_meta$PipelineIDs_NEW]

# Save cleaned DO_data for 02_CombiningScoresInCCA.R (legacy)
save(DO_meta, DO_lms, file = paste0(data_path, "/CleanedDO_syndromephenotyping.Rdata"))

# Longshanks - breeding family and sex
gdf <- geomorph.data.frame(
  shape = LS_lms,
  # fam = as.factor(LS_meta$breed_fam), # This has no effects on what we want... let's not control for this
  sex = ifelse(LS_meta$sex == "F", 0, 1),
  size = as.numeric(LS_csize)
)
sexmod <- 0.5
sizemod <- csize_mean

if(size_input){
  ls.lm <- suppressWarnings(procD.lm(shape ~ sex + size, data = gdf)); summary(ls.lm)
  datamod <- ~(sexmod + sizemod)
} else {
  ls.lm <- suppressWarnings(procD.lm(shape ~ sex, data = gdf)); summary(ls.lm)
  datamod <- ~(sexmod)
}

# predict shape based on mod parameters (use as mean)
mat <- model.matrix(datamod)
pred <- mat %*% ls.lm$coefficients
pred.lm <- arrayspecs(pred, p, k)[,,1]

if(summary(ls.lm)$table$`Pr(>F)`[1] <= 0.05){
  LS_lms <- array(mshape(LS_lms), dim = dim(LS_lms)) + arrayspecs(ls.lm$residuals, dim(LS_lms)[1], dim(LS_lms)[2])
  cat("Longshanks standardized\n")
} else {
  cat("Longshanks not standardized\n")
}

# Merge data
lms <- abind::abind(DO_lms, LS_lms)

DO_meta <- data.frame(
  biosample = DO_meta$PipelineIDs_NEW,
  group = "DO",
  sex = DO_meta$sex)

LS_meta$breed_fam <- NULL;LS_meta$generation <- NULL

meta <- bind_rows(DO_meta,LS_meta)
meta$group[meta$group != "DO"] <- "LS"

# remove duplicate data
rm(DO_meta, LS_meta, DO_lms, LS_lms)
rownames(meta) <- NULL

# get index for each group - makes subsetting easier
index_DO <- which(meta$group == "DO")
index_LS <- which(meta$group == "LS")

# align again
gpa_2 <- gpagen(lms)

# PCA
pca <- prcompfast(two.d.array(gpa_2$coords))

# Store mean shape
mean_shape <- mshape(lms)

# For Allometry analyses
save(list = c("pca","mean_shape", "csize_mean"), file = paste0(results_path, "/pca_space.RData"))

# Prune number of PCs - do not need to recalculate to save computation time
PCs_keep <- 1:45

# # Method to chooose number of PCs
# if(nPCs == "variance"){
#   cat("Prune PCs to 98% variance\n")
#   PCs_variance <- pca$sdev^2/sum(pca$sdev^2)
#   PCs_cumsum <- cumsum(PCs_variance)
#   PCs_keep <- which(PCs_cumsum <= 0.98)
# } else if(nPCs == "parallel"){
#   cat("Parallel analysis to determine # of PCs to keep\n")
#   pca_parallel <- PCAtools::parallelPCA(t(two.d.array(lms)), threshold = 0.99, niters = 1000, max.rank = 200); pca_parallel$n
#   PCs_keep <- 1:pca_parallel$n
# } else {
#   cat("Only keep significant PCs\n")
#   PCs_keep <- c()
#   for (i in 1:ncol(pca$x)){
#     test <- exactRankTests::perm.test(pca$x[index_DO, i], pca$x[index_LS, i])
#     if(test$p.value <= 0.01){
#       PCs_keep <- c(PCs_keep, i)}
#   }
#   PCs_keep <- PCs_keep[ifelse(PCs_keep < 500, T, F)]
# }

# Calculate %variance explained
cat("- Cumulative variance of kept PCs\n"); print((cumsum(pca$sdev^2)/sum(pca$sdev^2))[PCs_keep[length(PCs_keep)]])

# Define shape space
if(distance == "mahala"){
  mahal <- pca$x[,PCs_keep] / matrix(pca$sdev[PCs_keep], nrow(pca$x), length(PCs_keep), byrow=T)
} else { # untransformed
  mahal <- pca$x[,PCs_keep]}

# Define LS axis
# Method 1 - Difference of means
LS_axis <- colMeans(mahal[meta$group == "LS",]) - colMeans(mahal[meta$group == "DO",])

# Method 2 - shape ~ group model
gdf <- geomorph.data.frame(
  shape = mahal[meta$group == "LS" | meta$group == "DO",],
  group = meta$group[meta$group == "LS" | meta$group == "DO"]
)

lm.mahal <- procD.lm(shape ~ group, data=gdf, iter=1)

# Check if different methods agree
if(!unique(round(lm.mahal$coefficients[2,], 5) == round(LS_axis[], 5))){stop("Check ls axis calculation")}

# Subset scores by group
DO_scores <- mahal[index_DO,]
LS_scores <- mahal[index_LS,]

# Now calculate phenotyping scores
# LOO = leave one out

# Calculate DO scores on DO-LS axis
pheno <- rep(NA, nrow(DO_scores))
for (i in 1:nrow(DO_scores)){
  mahal_do_LOO <- colMeans(mahal[meta$group == "DO",][-i,])
  LS_axis <- colMeans(mahal[meta$group == "LS",]) - mahal_do_LOO
  pheno[i] <- cos(angle.calc(LS_axis, (DO_scores[i,]) - mahal_do_LOO))
}

# Calculate LS scores on DO-LS axis
LS_pheno <- rep(NA, nrow(LS_scores))
for (i in 1:nrow(LS_scores)){
  mahal_do <- colMeans(mahal[meta$group == "DO",])
  mahal_ls_LOO <- colMeans(mahal[meta$group == "LS",][-i,])
  LS_axis <- mahal_ls_LOO - mahal_do
  LS_pheno[i] <- cos(angle.calc(LS_axis, (LS_scores[i,]) - mahal_do))
}

# generate file for gwas
names(pheno) <- dimnames(lms)[[3]][index_DO]
write.csv(pheno, paste0(results_path, "/PHENO_", parameters, ".csv"))

#### VISUALIZATIONS ####
  if(vis_input){
  # Create data frame for histogram plot (plot_histogram.R)
  plot.df <- data.frame(
    Scores = c(pheno, LS_pheno),
    Group = meta$group
  ); plot.df$Group <- ifelse(plot.df$Group == "LS", LS_input, "DO")
  write.csv(plot.df, file = paste0(results_path, "/phenoplotting_", LS_input, ".csv"))
  
  # Now we plot morphs
  gdf <- geomorph.data.frame(
    shape = lms[,,meta$group == "DO"],
    score = pheno
  )
  
  lm.score <- procD.lm(shape ~ score, data = gdf);summary(lm.score)
  results <- summary(lm.score)$table
  write.csv(summary(lm.score)$table, paste0(results_path, "/ANOVA_shapebyscore.csv"))
  
  # Model scores
  selected.scores <- c(-1, 0, 1)
  mesh.names <- paste0("morph", c("min", "zero", "max"))
  
  for(i in 1:length(selected.scores)){
    datamod <- ~ selected.scores[i] # this matches the input of the linear model.
    mat <- model.matrix(datamod)
    pred <- mat %*% lm.score$coefficients
    
    pred.lm <- arrayspecs(pred, p, k) * mean(gpa$Csize)
    
    pred.mesh <- tps3d(atlas_mesh, atlas_lms, pred.lm[,,1])
    assign(mesh.names[i], pred.mesh)
    
    # # Plot meshes
    # shade3d(pred.mesh, col = "white", specular = "darkgrey")
    # view3d(180, -90, 0)
    # par3d(windowRect = c(20, 30, 4000, 4000))
    # rgl.snapshot(paste0(output_folder, "/", mesh.names[i], ".png"))
    # close3d()
  }
  
  # Read meshDist distances, if it exists | create them, if not
  if(file.exists(paste0(data_path, "/saved_dists_LS_QTL.Rds"))){saved_dists <- readRDS(paste0(data_path, "/saved_dists_LS_QTL.Rds"))} else {
    saved_dists <- max(abs(c(meshDist_wrapped(get0(mesh.names[1]), get0(mesh.names[2]))$dists, meshDist_wrapped(get0(mesh.names[3]), get0(mesh.names[2]))$dists)))
    saveRDS(saved_dists, paste0(data_path, "/saved_dists_LS_QTL.Rds"))
  }
  
  for(i in 1:length(mesh.names)){
    meshDist_wrapped(get0(mesh.names[i]), get0(mesh.names[2]), col = "reverse", dists = saved_dists)
    par3d(windowRect = c(20, 30, 4000, 2000))
    
    view3d(180, -90, 0)
    rgl.snapshot(paste0(results_path, "/", mesh.names[i], "_heatmap_side.png"))
    
    view3d(180, 0, 0)
    rgl.snapshot(paste0(results_path, "/", mesh.names[i], "_heatmap_top.png"))
    close3d()
  }
  
  # Heatmap legend - only need to generate once
  if(!file.exists(paste0(data_path, "/heatmap_dists_LS_QTL.png"))){
    png(file = paste0(data_path, "/heatmap_dists_LS_QTL.png"), width = 3, height = 8, units = "in", res= 300,pointsize = 20)
    meshDist_wrapped(get0(mesh.names[1]), get0(mesh.names[2]), dists = saved_dists)
    dev.off()
  }
  
  # generate meshdist gif
  gif <- meshDist_gif(lm.score$coefficients, max = 1, path = results_path, view = "side", atlas.mesh = atlas_mesh, atlas.lms = atlas_lms)
  image_write(image = gif,
              path = paste0(results_path, "/LSaxis_heatmap_side.gif"))
  file.remove(paste0(results_path ,"/", list.files(path = results_path, pattern = "temp")))
  
  # generate morphing gif (minus the heatmap!)
  if(interactive()){
    warpmovie3d(mesh1, mesh2, 15, palindrome = TRUE, folder=results_path, movie = "image")
  
    img_files <- list.files(results_path, pattern = "image")
    img_list <- lapply(paste0(results_path, "/", img_files), image_read)
    gif <- image_animate(image_join(img_list), fps=10)
    image_write(image = gif,
                path = paste0(results_path, "/LSaxis.gif"))
  
    file.remove(paste0(results_path, "/", img_files))
  }
  }
