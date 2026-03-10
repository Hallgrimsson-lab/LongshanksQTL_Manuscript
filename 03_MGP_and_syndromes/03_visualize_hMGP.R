# Visualize hMGP
library(ggplot2); library(ggrounded); library(ggpubr)

pca_files <- list.files(path = paste0(data_path, "Human_data"), pattern = "pca")

for (i in 1:length(pca_files)){
  assign(gsub(".csv","", pca_files[i]), read.csv(paste0(data_path,"Human_data/",pca_files[i]), row.names = 1))
}

# Load atlas and angles
source("REPLACE_PATH_HERE")
load("REPLACE_PATH_HERE")
views <- c("frontview", "sideview", "angleview")
atlas <- tps3d(atlas, as.matrix(t(atlas$vb[1:3,])), as.matrix(pca_avg))

# Set results path
output <- paste0("Results/MGP_", LS_input, "/")

# Read in pls file
pls <- get0(paste0(LS_input, "_pls"))

# Mean shape
pheno1 <- colMeans(Y) # average PC score
pheno1 <- pca_avg + row2array3d(t(as.matrix(pca_eigvec) %*% pheno1), Nlandmarks = dim(pca_avg)[1])[,,1]
pheno1 <- as.matrix(pheno1)

# PLS scores
pls.scores <- pls$right.pls.vectors[,1] # specify first pls axis
pheno2 <- as.matrix(pls.scores * as.numeric(pca_eigstd$x)) # Remove standardization
pheno2 <- pca_avg + row2array3d(t(as.matrix(pca_eigvec) %*% pheno2), Nlandmarks = dim(pca_avg)[1])[,,1]
pheno2 <- as.matrix(pheno2)

# # Test calculations
# test <- atlas
# test$vb[1:3,] <- t(pheno2); shade3d(test, col = "white")
# close3d()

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

morphlist <- ls(pattern = "morph")

while (rgl.cur() > 0) {close3d()}

# plain morphs
for(i in 1:length(morphlist)){
  shade3d(get0(morphlist[i]), col = "white", specular = 1)
  par3d(windowRect = c(0, 0, 2500, 2500))
  for(j in 1:length(views)){
    view3d(userMatrix = get0(views[j]))
    if(LS_input == "LS2"){bg3d(color = "#efefef")}
    rgl.snapshot(paste0(output, morphlist[i], "_", views[j], ".png"))
    }
  clear3d()
}
close3d()

# heatmaps
for(i in 1:length(morphlist)){
  heatmap_morph <- meshDist_wrapped(get0(morphlist[i]), meanmorph, col = "reverse")
  par3d(windowRect = c(100, 100, 2500, 2500))
  for(j in 1:length(views)){
    view3d(userMatrix = get0(views[j]))
    if(LS_input == "LS2"){bg3d(color = "#efefef")}
    rgl.snapshot(paste0(output, "HM_", morphlist[i], "_", views[j], ".png"))
  }
  close3d()
}

# save heatmap dists
pdf(paste0(output, "heatmaplegend.pdf"), width = 2, height = 4)
meshDist_wrapped(get0(morphlist[i]), meanmorph, dists = max(abs(heatmap_morph$dists)))
dev.off()

####
# Plot gene loadings

LS_colour <- c("#2166AC", "#910D26")
# LS_colour <- LS_colour[as.numeric(gsub(".*?([0-9]+).*", "\\1", LS_input))]

gene_categories <- data.frame(
  Genes = toupper(c("Arl4c", "Cftr", "Rhoc", "Papss1", "Cry1", "Grid1",
                    "Edil3", "E2f1", "Ahcy", "Pdgfrl", "Sh3bgrl")),
  Test = factor(c(rep("LS1", 6), rep("LS2", 5)), levels = c("LS1", "LS2"))
)

gene_loadings <- data.frame(
  Genes = factor(names(LS_pls$left.pls.vectors[,1])),
  Loadings = LS_pls$left.pls.vectors[,1]
)

gene_loadings <- left_join(gene_loadings, gene_categories, by = "Genes")

mytheme <- theme_light() + theme(text = element_text(size = 7),
                                 axis.text.x = element_text(angle = 45, hjust=0),
                                 axis.title.x = element_blank(),
                                 axis.title.y = element_blank(),
                                 legend.box.background = element_rect(color = theme_light()$panel.border$colour, linewidth = 0.25),
                                 legend.box.margin = margin(1, 1, 1, 1),
                                 legend.position = c(0.75, 0.10),
                                 legend.title=element_blank(),
                                 legend.key.size = unit(8, 'pt'),
                                 panel.grid.major = element_blank(),
                                 panel.grid.minor = element_blank(),
                                 plot.title = element_blank(),
                                 plot.margin = unit(c(0.3, 0.3, 0.3, 0.3), "cm")
                                 )

loadings_plot <- ggplot(data = gene_loadings, aes(x = reorder(Genes, -abs(Loadings)), y = Loadings, fill = Test, color = Test)) +
  geom_col(width = 0.7) +
  scale_fill_manual(values = scales::alpha(c("#2166AC", "#910D26"), 0.8)) +
  scale_color_manual(values = scales::alpha(c("#2166AC", "#910D26"), 1)) +
  # ylim(y_lim) +
  # xlab("LS1") +
  geom_hline(yintercept=0, color = "#dddddd", linewidth=0.5) +
  mytheme + theme(axis.text.x.top = element_text(vjust = 0.1)) +
  scale_x_discrete(position = "top")

ggsave(paste0(output, "Gene_Loadings.pdf"), loadings_plot, width=54, height=108, units="mm", dpi = 300)

png(file = paste0(output,"Gene_Loadings.png"), width = 3, height = 6, units = "in", res = 300)
print(loadings_plot)
dev.off()

saveRDS(loadings_plot, "loadings_plot.Rds")
