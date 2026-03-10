# Comparing MGP axis to other disease axes in facebase
rm(list = ls()); gc()

wd <- dirname(rstudioapi::getSourceEditorContext()$path)
setwd(wd)

# Set up paths
data_path <- paste0(dirname(wd),"/Data/")
misc_path <- "REPLACE_PATH_HERE" # path to my scripts and functions
storage4 <- "REPLACE_PATH_HERE"

# Load data_prep environment
load(paste0(data_path, "PCspace_Wsyndromes.Rdata"))

LS_input <- "LS"
output <- paste0("Results/MGP_", LS_input, "/")

# Load packages
library(Morpho)
library(geomorph)
library(abind)
library(PCAtools)
library(devtools)
library(dplyr)
library(stringr)

# Load David's scripts
if (!requireNamespace("Jovid", quietly = TRUE)) {
  install_github("https://github.com/J0vid/Jovid")}; library(Jovid)

source("REPLACE_PATH_HERE")
atlas <- tps3d(atlas, as.matrix(t(atlas$vb[1:3,])), as.matrix(mshape))
# Remove controls
syndromes <- syndromes[-1]


etio <- read.csv("REPLACE_PATH_HERE", header = FALSE)[,1:3]
etio <- etio[etio$V3 %in% c("monogenic"),]
colnames(etio) <- c("short", "colour", "genetic")

# get syndrome names from dataset and rename to truncated versions
syndromes_x <- data.frame(
  full = syndromes,
  short = gsub(" Syndrome", "", syndromes)
)

# Manually replace RCDP because its too long
# syndromes_x$short[which(syndromes_x$full == "Rhizomelic Chondrodysplasia Punctata")] <- "RCDP"

etio$short <- gsub("[[:punct:]]", "-", etio$short)
syndromes_x <- na.omit(left_join(syndromes_x, etio, by = "short"))
rownames(syndromes_x) <- NULL

syndromes <- syndromes[syndromes %in% syndromes_x$full]

cov_filter <- cov_syndromic[cov_syndromic$Syndrome %in% syndromes_x$full,]
pc_scores_syndromic <- pc_scores_syndromic[rownames(pc_scores_syndromic) %in% cov_filter$Image_Name,]

# Create a table for syndrome names
syndrome_f <- as.data.frame(table(cov_filter$Syndrome))
colnames(syndrome_f) <- c("full", "n")

syndromes_info <- left_join(syndromes_x, syndrome_f, by = "full") %>%
  dplyr::select(full, colour, n)

colnames(syndromes_info) <- c("Syndrome", "Etiology", "n")
write.csv(syndromes_info, paste0(output, "syndromes_info.csv"))

#### Correct syndromic shapes ####

# match data frame to data_prep.R
gdf2 <- data.frame(Sex = as.factor(cov_filter$Sex),
                   Age = cov_filter$Age,
                   Age2 = (cov_filter$Age)^2,
                   Height = cov_filter$Height_Cm,
                   Weight = cov_filter$Weight_Kg)

# predict fitted values based on previous model
fitted <- predict(lm, newdata = gdf2)
# take residuals
corr_shapes_syndromic <- pc_scores_syndromic - fitted$mean
# add mean back
corr_shapes_syndromic <- sweep(corr_shapes_syndromic, MARGIN = 2, STATS = colMeans(pc_scores), FUN = "+")

# combine dataframes
corr_shapes <- rbind(corr_shapes, corr_shapes_syndromic)
cov <- rbind(cov, cov_filter)

#### end ####

# Transform to mahalanobis space
mahal <- sweep(corr_shapes, 2, eigensdev, FUN = "/")

# Generate syndrome means from corrected shapes
syndrome_means_pc <- matrix(NA, nrow = length(syndromes), ncol = ncol(corr_shapes))
rownames(syndrome_means_pc) <- syndromes
for(i in 1:nrow(syndrome_means_pc)){
  syndrome_means_pc[i,] <- colMeans(corr_shapes[cov$Syndrome == rownames(syndrome_means_pc)[i],])}

# Again, with mahalanobis scores
syndrome_means_mahal <- matrix(NA, nrow = length(syndromes), ncol = ncol(corr_shapes))
rownames(syndrome_means_mahal) <- syndromes
for(i in 1:nrow(syndrome_means_mahal)){
  syndrome_means_mahal[i,] <- colMeans(mahal[cov$Syndrome == rownames(syndrome_means_mahal)[i],])}

# Take the control PC scores from the MGP
Y <- read.csv(paste0(data_path, "Human_data/pca_scores.csv"), row.names = 1)
Y_mahal <- sweep(as.matrix(Y), 2, eigensdev, FUN = "/")

# for (j in 1:2){
  
  # Read pls object
  PLS <- readRDS(paste0(output, "pls.rds")) # pls object
  
  MGP_pc <- (PLS$right.pls.vectors[,1] * eigensdev) - colMeans(Y)
  MGP_mahal <- (PLS$right.pls.vectors[,1]) - colMeans(Y_mahal)
  
  # # Visual check of MGP pc scores
  # pheno1 <- colMeans(Y)
  # pheno1 <- mshape + row2array3d(t(as.matrix(eigenvect) %*% pheno1), Nlandmarks = dim(mshape)[1])[,,1]
  # pheno1 <- as.matrix(pheno1)
  # 
  # pheno2 <- colMeans(Y) + as.matrix(MGP_pc) # Remove standardization
  # pheno2 <- mshape + row2array3d(t(as.matrix(eigenvect) %*% pheno2), Nlandmarks = dim(mshape)[1])[,,1]
  # 
  # test <- atlas
  # test$vb[1:3,] <- t(pheno2)
  # shade3d(test, col = "white")
  
  # Create empty matrix and 
  syn_axes_pc <- syndrome_means_pc; syn_axes_pc[,] <- NA
  syn_corr <- data.frame(names = rownames(syn_axes_pc), r_pc = NA, r_mahal = NA)
  syn_axes_mahal <- syndrome_means_mahal; syn_axes_mahal[,] <- NA

  for (i in 1:length(syndromes)){
    syn_axes_mahal[i,] <- syndrome_means_mahal[i,] - colMeans(Y_mahal)
    syn_corr$r_mahal[i] <- cos(angle.calc(MGP_mahal, syn_axes_mahal[i,]))
  }
  
  write.csv(syn_corr, file = paste0(output, "syndrome_correlations.csv"), row.names = F)

# Visualize max correlation
max_corr <- syn_corr$names[which.max(abs(syn_corr$r_mahal))]
  
# Mean shape
pheno1 <- colMeans(Y)
pheno1 <- mshape + row2array3d(t(as.matrix(eigenvect) %*% pheno1), Nlandmarks = dim(mshape)[1])[,,1]
pheno1 <- as.matrix(pheno1)

pheno2 <- colMeans(Y) + syndrome_means_pc["Achondroplasia",]
pheno2 <- mshape + row2array3d(t(as.matrix(eigenvect) %*% pheno2), Nlandmarks = dim(mshape)[1])[,,1]

test <- atlas
test$vb[1:3,] <- t(pheno2)
shade3d(test, col = "white")

# Shape effect
tmpdiff <- (pheno2 - pheno1) # difference of means

# Calculate scaling factor
Pdist <- sqrt(sum((tmpdiff)^2))
scale <- (0.10/2)/Pdist 

# Exaggerated morphs
tmpdiff_max <- pheno1 + (scale*tmpdiff)
tmpdiff_min <- pheno1 - (scale*tmpdiff)

minmorph <- maxmorph <- meanmorph <- atlas

meanmorph$vb[1:3,] <- t(pheno1)
minmorph$vb[1:3,] <- t(tmpdiff_max)
maxmorph$vb[1:3,] <- t(tmpdiff_min)

morphlist <- c("minmorph", "maxmorph", "meanmorph")

# PLS scores
pls.scores <- PLS$right.pls.vectors[,1] # specify first pls axis
mgp_pheno <- colMeans(Y) + as.matrix(pls.scores * eigensdev) # Remove standardization
mgp_pheno <- restoreShapes(as.numeric(mgp_pheno), as.matrix(eigenvect), mshape)

# Shape effect
MGP_tmpdiff <- (mgp_pheno - pheno1) # difference of means

# Calculate scaling factor
Pdist <- sqrt(sum((MGP_tmpdiff)^2))
scale <- (0.10/2)/Pdist 

# Exaggerated morphs
MGP_tmpdiff_max <- pheno1 + (scale*MGP_tmpdiff)
MGP_tmpdiff_min <- pheno1 - (scale*MGP_tmpdiff)

MGP_minmorph <- MGP_maxmorph <- atlas

MGP_minmorph$vb[1:3,] <- t(MGP_tmpdiff_max)
MGP_maxmorph$vb[1:3,] <- t(MGP_tmpdiff_min)

shade3d(MGP_minmorph, col = "white")
open3d()
shade3d(MGP_maxmorph,col ="white")

views <- c("frontview", "sideview")

while (rgl.cur() > 0) {
  close3d()  # Close all windows one by one
}

# plain morphs of syndrome
for(i in 1:length(morphlist)){
  shade3d(get0(morphlist[i]), col = "white", specular = 1)
  par3d(windowRect = c(100, 100, 2500, 2500))
  for(j in 1:length(views)){
    view3d(userMatrix = get0(views[j]))
    if(LS_input == "LS2"){bg3d(color = "#DEDEDE")}
    rgl.snapshot(paste0(output,"correlation_images/", morphlist[i], "_", views[j], ".png"))
  }
  clear3d()
}
close3d()
# source("/home/kristen/Documents/bhlab_misc/Atlas/HumanAtlas_loading.R")

# heatmaps of max corr syndrome
for(i in 1:length(morphlist)){
  meshDist_wrapped(get0(morphlist[i]), meanmorph, col = "reverse", from = -0.002321382, to=0.002321382)
  par3d(windowRect = c(100, 100, 2500, 2500))
  for(j in 1:length(views)){
    view3d(userMatrix = get0(views[j]))
    if(LS_input == "LS2"){bg3d(color = "#DEDEDE")}
    rgl.snapshot(paste0(output, "/correlation_images/HM_", morphlist[i], "_", views[j], ".png"))
  }
  close3d()
}

colnames(syndromes_x)[1] <- "names"
ggdf <- left_join(syn_corr, syndromes_x, by = "names")

syndrome_plot <- ggplot(data = ggdf, aes(x = reorder(short, -abs(r_mahal)), y = r_mahal, fill = colour, color = colour)) +
  geom_col(width = 0.6) +
  scale_fill_manual(values = scales::alpha(c("#d4aaaa", "#6e0505",  "#a65f12",  "#d5a700",  "#445426",  "#9aab77",  "#6080b0",  "#052748"), 0.8)) +
  scale_color_manual(values = scales::alpha(c("#d4aaaa", "#6e0505",  "#a65f12",  "#d5a700",  "#445426",  "#9aab77",  "#6080b0",  "#052748"), 1)) +
  theme_light() +
  # ylab(NULL) +
  # xlab("") +
  # labs(title = "Syndrome comparisons") + 
  ylab("Phenotypic similarity (cosine angle)") +
  xlab("Syndromes") +
  ylim(0, 0.49) +
  theme(text = element_text(size = 7),
        axis.text.x = element_text(angle = 45, vjust = 1, hjust=1, size = 6),
        # axis.title.x = element_blank(),
        axis.title.y = element_text(margin = margin(r = 0.5, unit = "cm")),
        legend.box.background = element_rect(color = theme_light()$panel.border$colour, linewidth = 0.25),
        legend.box.margin = margin(3, 3, 3, 3),
        legend.position = c(0.88, 0.73),
        legend.title=element_blank(),
        legend.key.size = unit(8, 'pt'),
        panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        plot.margin = unit(c(0.5, 0.5, 0.5, 0.5), "cm"),
        plot.title = element_text(hjust = 0.5)
  );print(syndrome_plot)

ggsave(paste0(output, "syndrome_corr.pdf"), syndrome_plot, width=180, height=100, units="mm", dpi = 300)

saveRDS(syndrome_plot, "syndrome_plot.Rds")

# png(paste0(output, "syndrome_corr.png"), height = 10, width = 20, units = "in", res = 300)
# syndrome_plot
# dev.off()
# 
# pdf(paste0(output, "syndrome_corr.pdf"), height = 10, width = 20)
# syndrome_plot
# dev.off()
