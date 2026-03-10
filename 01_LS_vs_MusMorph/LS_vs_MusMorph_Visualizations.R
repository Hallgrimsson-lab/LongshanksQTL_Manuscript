# Create morphs for figure

# Clear environment
rm(list = ls())

# Set working directory to script location
wd <- dirname(rstudioapi::getSourceEditorContext()$path); setwd(wd)

# Set up paths and/or paramaters
data_path <- paste0(dirname(wd),"/Data")

# Load workspace
load(paste0(data_path, "/LS_vs_MusMorph_results.Rdata"))

# Load atlas and plotting tools
source("REPLACE_PATH_HERE.R")
source("REPLACE_PATH_HERE.R")

####

pca_mean <- matrix(pca$center, nrow = 748, ncol = 3, byrow=T)

# Visualize Longshanks axes
LS_shape_pc <- pca$x[rownames(pca$x) %in% LS_meta$biosample,1:n_pc]
CD1_shape <- colMeans(LS_shape_pc[LS_meta$group == "C",])
LS1_axis <- colMeans(LS_shape_pc[LS_meta$group == "1",]) - CD1_shape
LS2_axis <- colMeans(LS_shape_pc[LS_meta$group == "2",]) - CD1_shape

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
  view3d(180,-90, 0)
  par3d(windowRect = c(20, 30, 4000, 2000))
  rgl.snapshot(paste0(results_path, "/LS", i, ".png"))
  close3d()
}

# Visualize the comparison
meshDist_wrapped(ls1_morph, ls2_morph, col = "reverse", dists = saved_dists)
view3d(180,-90, 0)
par3d(windowRect = c(20, 30, 4000, 2000))
rgl.snapshot(paste0(results_path, "/LS1v2.png"))
close3d()

####

# visualize mutants
# select max, min, and min(absolute) angles for each LS1 and LS2
mutants_vis <- rownames(mutant_axis_angles)[c(which.max(mutant_axis_angles$LS1), which.min(mutant_axis_angles$LS1),  which.min(abs(mutant_axis_angles$LS1)))]
mutants_vis <- c(mutants_vis, rownames(mutant_axis_angles)[c(which.max(mutant_axis_angles$LS2), which.min(mutant_axis_angles$LS2),  which.min(abs(mutant_axis_angles$LS2)))])
mutants_vis <- unique(mutants_vis)

for(i in 1:length(mutants_vis)){
  jmutant <- mutant_meta[mutant_meta$Gene == mutants_vis[i],]
  
  # Check controls and mutants sample sizes
  control_shape <- jmutant$Biosample[jmutant$groupfinal == "control"]
  mutant_shape <- jmutant$Biosample[jmutant$groupfinal == "mutant"]
  
  # Controls first
  if(length(control_shape) < 3){
    # match based on strain, experimental group, life phase
    possible_controls <- mutant_meta[mutant_meta$Strain %in% jmutant$Strain &
                                       mutant_meta$group == "wild" & 
                                       !is.na(mutant_meta$group) &
                                       mutant_meta$Life_Phase %in% jmutant$Life_Phase,]
    control_shape <- unique(c(control_shape, possible_controls$Biosample))
    
    # Check if there are enough controls now
    if(length(control_shape) >= 3){
      mutant_test_info[j, "Control"] <- paste0(control_shape, collapse = ", ")
      mutant_test_info[j, "nControl"] <- length(control_shape)
    } else {
      cat("\nNo suitable controls for",mutant_list[j])
    }
  } else { # Sample has controls
    mutant_test_info[j, "Control"] <- paste0(unique(jmutant$Genotype[jmutant$groupfinal == "control"]), collapse = ", ")
    mutant_test_info[j, "nControl"] <- length(jmutant$Genotype[jmutant$groupfinal == "control"])
  }
  
  control_shape <- colMeans(pca$x[control_shape, 1:n_pc])
  mutant_shape <- colMeans(pca$x[mutant_shape, 1:n_pc])
  
  tmpdiff <- mutant_shape - control_shape
  Pdist <- sqrt(sum((tmpdiff)^2))
  scale <- (0.08/2)/Pdist
  
  mutant_shape <- control_shape + (scale*tmpdiff)
  
  control_mshape <- pca$rotation[,1:n_pc] %*% control_shape
  mutant_mshape <- pca$rotation[,1:n_pc] %*% mutant_shape
  
  control_mshape <- (matrix(control_mshape, nrow = 748, ncol = 3, byrow = T) + pca_mean)*mean(gpa$Csize)
  mutant_mshape <- (matrix(mutant_mshape, nrow = 748, ncol = 3, byrow = T) + pca_mean)*mean(gpa$Csize)
  
  control_mshape <- tps3d(atlas_mesh, atlas_lms, control_mshape)
  mutant_mshape <- tps3d(atlas_mesh, atlas_lms, mutant_mshape)
  
  if(!exists("saved_dists")){
    saved_dists <- max(abs(meshDist_wrapped(control_mshape, mutant_mshape)$dists))
  }
  
  meshDist_wrapped(mutant_mshape, control_mshape, col = "reverse", dists = saved_dists)
  view3d(180,-90, 0)
  par3d(windowRect = c(20, 30, 4000, 2000))
  rgl.snapshot(paste0(results_path, "/", mutants_vis[i], ".png"))
  close3d()
}

png(file = paste0(results_path, "/heatmap_dists.png"), width = 3, height = 8, units = "in", res= 300,pointsize = 20)
meshDist_wrapped(mutant_mshape, control_mshape, dists = saved_dists)
dev.off()
