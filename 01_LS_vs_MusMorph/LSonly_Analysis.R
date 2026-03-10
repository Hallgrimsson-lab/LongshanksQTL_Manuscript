# Shape analysis comparing LS shape to MusMorph mouse mutants


# Clear environment
rm(list = ls())

# Set working directory to script location
wd <- dirname(rstudioapi::getSourceEditorContext()$path)
setwd(wd)

# ------------------------- #
# Set parameters
control_sex <- T # Do you want to control for sex?
control_size <- F # Do you want to control for size?

mahalanobis_shapespace <- T # Use Mahalanobis shape space?

# Set up paths and/or paramaters
data_path <- paste0(dirname(wd),"/Data")
results_path <- paste0(wd, "/Results")
# ------------------------- #

# LOAD REQUIRED DATA

library(ggplot2)
library(ggpubr)
library(ggrounded)

# Load atlas and plotting tools
source("REPLACE_PATH_HERE.R")
source("REPLACE_PATH_HERE.R")

# Load JDA's functions
if (!requireNamespace("Jovid", quietly = TRUE)) {install_github("https://github.com/J0vid/Jovid")}; library(Jovid)

# Read LS data
LS_lms <- readRDS(paste0(data_path, "/LS_lms_cleaned.rds"))
LS_meta <- readRDS(paste0(data_path, "/LS_meta_cleaned.rds"))

# -------------------------- #

# START ANALYSIS

# align
gpa <- gpagen(LS_lms)

# # store mean shape
# mean <- tps3d(atlas_mesh, atlas_lms, mshape(gpa$coords))

# control for sex and csize
control <- geomorph.data.frame(
  shape = gpa$coords,
  sex = LS_meta$sex,
  size = gpa$Csize
)

# Set conditions
control_sex_mod <- control_sex; control_size_mod <- control_size
control_mod <- F

# Compute and then refine the model
cat("- Evaluate linear model to control for variables\n")
while(any(control_sex_mod, control_size_mod)){
  if(control_sex_mod & control_size_mod){ # if both terms should be controlled for
    # control for all terms
    control.lm <- procD.lm(shape ~ sex + size + sex:size, data = control)
    # Check which terms are significant
    if(all(na.omit(control.lm$aov.table[,"Pr(>F)"]) > 0.05)){ # all insig.?
      # yes? exit loop and do not control
      control_sex_mod <- F; control_size_mod <- F; control_mod <- F
    } else if(all(na.omit(control.lm$aov.table[,"Pr(>F)"]) <= 0.05)){ # all significant?
      # yes? exit loop and control
      control_sex_mod <- F; control_size_mod <- F; control_mod <- T
      # no? check if its only the interaction term that is insignificant
    } else if (control.lm$aov.table["sex:size","Pr(>F)"] > 0.05 & all(na.omit(control.lm$aov.table[rownames(control.lm$aov.table) != "sex:size", "Pr(>F)"]) <=0.05)){
      # yes? remove interaction term, exit loop, and control
      control.lm <- procD.lm(shape ~ sex + size, data = control)
      control_sex_mod <- F; control_size_mod <- F; control_mod <- T
      # now check the inverse: is only the interaction term significant?
    } else if (control.lm$aov.table["sex:size","Pr(>F)"] <= 0.05 & all(na.omit(control.lm$aov.table[rownames(control.lm$aov.table) != "sex:size", "Pr(>F)"]) > 0.05)){
      # if yes, then the model is fine, control for all and exit loop
      control_sex_mod <- F; control_size_mod <- F; control_mod <- T
    } else { # something is insignificant, identify the culprit, then loop
      control_sex_mod  <- control.lm$aov.table["sex", "Pr(>F)"] <= 0.05
      control_size_mod <- control.lm$aov.table["size", "Pr(>F)"] <= 0.05
    }
    
    # Now control for simpler cases (only one variable)
  } else if(control_sex_mod & control_size_mod==F){
    control.lm <- procD.lm(shape ~ sex, data = control)
    # evaluate
    if(control.lm$aov.table["sex","Pr(>F)"] <= 0.05){
      control_sex_mod <- F; control_mod <- T
    } else {control_sex_mod <- F; control_mod <- F}
  } else if(control_size_mod & control_sex_mod==F){
    # control for sex
    control.lm <- procD.lm(shape ~ size, data = control)
    # evaluate
    if(control.lm$aov.table["size","Pr(>F)"] <= 0.05){
      control_size_mod <- F; control_mod <- T
    } else {control_size_mod <- F; control_mod <- F}
  }
}

# control
if(control_mod){
  cat(" - controlled for:", rownames(control.lm$coefficients)[-1], "\n")
  coords <- array(mshape(gpa$coords), dim = dim(gpa$coords)) + arrayspecs(control.lm$residuals, dim(gpa$coords)[1], dim(gpa$coords)[2])
} else {
  cat(" - no variables to control\n")
  coords <- gpa$coords
}

pca <- prcompfast(two.d.array(coords))

# determine # of dimensions = parallel pca
# n_pc <- paran::paran(two.d.array(coords), iterations = 20)
# n_pc <- n_pc$n

n_pc <- 14

cat("- Include", n_pc, "PCs, according to parallel analysis")
#####

# Visualize last PC included

# p <- 748
# k <- 3
# var <- (pca$sdev^2)/(cumsum(pca$sdev^2)[length(pca$sdev)])
# cum_var <- cumsum(var)[n_pc]
# 
# pca_mean <- matrix(pca_ctl$center, nrow = 748, ncol = 3, byrow=T)
# 
# # dummy matrix
# pc_max <- matrix(0, nrow = nrow(pca$x), ncol = n_pc)
# for(i in 1:n_pc){
#   pc_max[i,i] <- pca$sdev[i]*3
# }
# 
# pc_min <- -pc_max
# 
# pc_landmarks_min <- pc_landmarks_max <- NULL
# 
# for(i in 1:n_pc){
#   pc_landmarks_max[[i]] <- matrix((pca_ctl$rotation[,1:n_pc] %*% pc_max[i,]), nrow = p, ncol = k, byrow=T) + pca_mean
#   pc_landmarks_min[[i]] <- matrix((pca_ctl$rotation[,1:n_pc] %*% pc_min[i,]), nrow = p, ncol = k, byrow=T) + pca_mean
# }
# 
# pc45_min <- tps3d(atlas_mesh, atlas_lms, pc_landmarks_min[[n_pc]])
# pc45_max <- tps3d(atlas_mesh, atlas_lms, pc_landmarks_max[[n_pc]])
# meshDist(pc45_min, pc45_max, rampcolors = coloursofthewind)
# 
# # Rshiny - OUTPUT 1
# par3d(windowRect = c(20, 30, 4000, 4000))
# view3d(180, -90, 0); rgl.snapshot(paste0(paste0(results_path, "/parallel_PC", n_pc, "_lateral.png")))
# view3d(180, 0, 0); rgl.snapshot(paste0(results_path, "/parallel_PC", n_pc, "_superior.png"))

#####

# Test pairwise shape differences

?p.adjust
library(dplyr)
LS_meta <- LS_meta %>%
  mutate(group = recode(group,
                        "C" = "CTL",
                        "1" = "LS1",
                        "2" = "LS2"))

pairwise <- combn(unique(LS_meta$group), m = 2)
LS_grouptests <- data.frame(
  Groups = paste0(pairwise[1,]," - ", pairwise[2,]),
  rsq = NA,
  fvalue = NA,
  pvalue = NA
)

for(i in 1:ncol(pairwise)){
  not_index <- setdiff(unique(LS_meta$group), pairwise[,i])
  testgdf <- geomorph.data.frame(
    shape = pca$x[rownames(pca$x) %in% LS_meta$biosample[LS_meta$group != not_index], 1:n_pc],
    group = LS_meta$group[LS_meta$group != not_index]
  )
  testregress <- procD.lm(shape ~ group, data = testgdf, RRPP = T); summary(testregress)
  LS_grouptests[i,2:4] <- testregress$aov.table[1,c("Rsq", "F", "Pr(>F)")]
  
}

# Adjust p-values (instead of adjusting alpha)
LS_grouptests$padjusted <- p.adjust(LS_grouptests$pvalue, method = "bonferroni")

# save group tests
write.csv(LS_grouptests, file = paste0(results_path, "/LS_grouptests.csv"), row.names = F)

######################

# Visualize Longshanks axes

# Save mean PC scores
pca_mean <- matrix(pca$center, nrow = 748, ncol = 3, byrow=T)

LS_shape_pc <- pca$x[rownames(pca$x) %in% LS_meta$biosample,1:n_pc]
CD1_shape <- colMeans(LS_shape_pc[LS_meta$group == "CTL",])
LS1_axis <- colMeans(LS_shape_pc[LS_meta$group == "LS1",]) - CD1_shape
LS2_axis <- colMeans(LS_shape_pc[LS_meta$group == "LS2",]) - CD1_shape

control_mshape <- pca$rotation[,1:n_pc] %*% CD1_shape
control_mshape <- (matrix(control_mshape, nrow = 748, ncol = 3, byrow = T) + pca_mean)*mean(gpa$Csize)
control_mshape <- tps3d(atlas_mesh, atlas_lms, control_mshape)

morphs <- c("ls1_morph", "ls2_morph")
# saveRDS(saved_dists, file = paste0(data_path, "/saved_dists_temp.Rds"))
# saved_dists <- readRDS(paste0(data_path, "/saved_dists_temp.Rds"))

# Plot the Longshanks axis too
for(i in 1:2){
  if(i == 1){axis <- LS1_axis} else {axis <- LS2_axis}
  tmpdiff <- axis
  Pdist <- sqrt(sum((tmpdiff)^2))
  scale <- (0.08/2)/Pdist
  
  mutant_mshape <- pca$rotation[,1:n_pc] %*% (CD1_shape + (scale*tmpdiff))
  mutant_mshape <- (matrix(mutant_mshape, nrow = 748, ncol = 3, byrow = T) + pca_mean)*mean(gpa$Csize)
  mutant_mshape <- tps3d(atlas_mesh, atlas_lms, mutant_mshape)
  
  assign(morphs[i], mutant_mshape)
  
  if(!exists("saved_dists")){
    saved_dists <- max(abs(meshDist_wrapped(control_mshape, mutant_mshape)$dists))
  }
  
  meshDist_wrapped(mutant_mshape, control_mshape, col = "reverse", dists = saved_dists)
  par3d(windowRect = c(20, 30, 4000, 2000))
  view3d(180,-90, 0)
  rgl.snapshot(paste0(results_path, "/LS", i, "_lateral.png"))
  view3d(180,0, 0)
  rgl.snapshot(paste0(results_path, "/LS", i, "_superior.png"))
  close3d()
}

# Visualize the comparison
meshDist_wrapped(ls1_morph, ls2_morph, col = "reverse", dists = saved_dists)
par3d(windowRect = c(20, 30, 4000, 2000))
view3d(180,-90, 0)
rgl.snapshot(paste0(results_path, "/LS1v2_lateral.png"))
view3d(180,0, 0)
rgl.snapshot(paste0(results_path, "/LS1v2_superior.png"))
close3d()

# save heatmap
png(paste0(results_path, "/LongshanksHeatmap.png"), width = 3, height = 5, res = 300, units = "in")
meshDist_wrapped(mutant_mshape, control_mshape, dists = saved_dists)
dev.off()



