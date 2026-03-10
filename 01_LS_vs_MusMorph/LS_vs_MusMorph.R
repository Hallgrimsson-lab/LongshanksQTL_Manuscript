# Shape analysis comparing LS shape to MusMorph mouse mutants


# Clear environment
rm(list = ls())

# Set working directory to script location
wd <- dirname(rstudioapi::getSourceEditorContext()$path)
setwd(wd)

# ------------------------- #
# Set parameters
control_sex <- T # Do you want to control for sex?
control_size <- T # Do you want to control for size?

include_insigshape <- T # Do you want to include insignificant shape effects in the barplot?
mahalanobis_shapespace <- T # Use Mahalanobis shape space?
use_cosangle <- T # T: cos angle, F: correlation
pval_cutoff <- 0.2 # alpha - Testing shape diff between mutants vs respective controls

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

# Musmorph load all
load(paste0(data_path, "/bhlab_musmorph_data.Rdata"))

# Download classifications - created in excel
mutant_class <- read.csv(paste0(data_path, "/mutant_classes.csv"))[,-1]

# -------------------------- #

# START ANALYSIS

# merge LS and mutants
c_lms <- abind::abind(LS_lms, mutant_lms)

# align
gpa <- gpagen(c_lms)

# merge pertinent meta
c_meta <- data.frame(
  sex = c(LS_meta$sex, mutant_meta$Sex),
  size = log(gpa$Csize))

# # store mean shape
# mean <- tps3d(atlas_mesh, atlas_lms, mshape(gpa$coords))

# control for sex and csize
control <- geomorph.data.frame(
  shape = gpa$coords,
  sex = c(LS_meta$sex, mutant_meta$Sex),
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

#### split PCA start #####
# define pca by wildtype animals

# mut_ids <- na.omit(c(LS_meta$biosample[LS_meta$group != "C"], mutant_meta$Biosample[mutant_meta$group != "wild"]))
# ctl_ids <- na.omit(c(LS_meta$biosample[LS_meta$group == "C"], mutant_meta$Biosample[mutant_meta$group == "wild"]))
# 
# pca_ctl <- prcompfast(two.d.array(coords)[ctl_ids,])
# 
# # now get other PC scores
# pca_mut <- getPCscores(coords[,,mut_ids], pca_ctl$rotation, gpa$consensus)
# # combine matrices
# pca_c <- rbind(pca_ctl$x, pca_mut)
# # reorder based on meta and imitate prcomp output
# mutant_meta <- mutant_meta[mutant_meta$Biosample %in% rownames(pca_c),]
# pca <- NULL
# pca$x <- pca_c[c(mutant_meta$Biosample, LS_meta$biosample),]
# pca$sdev <- apply(pca$x, 2, sd)


#### split PCA end #### 
# define pca by pooled groups
pca <- prcompfast(two.d.array(coords))

# determine # of dimentiosn = parallel pca
# n_pc <- n_pc$n
# n_pc <- paran::paran(two.d.array(coords), iterations = 10)

n_pc <- 15

# cumulative variance
# Summarize the pca
summary_pca <- summary(pca)$importance
# Extract cumulative variation
cumulative <- summary_pca[3,]
# variance of threshold
var_parallel <- cumulative[n_pc]; var_parallel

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

# Test LS1 vs LS2 shape differences
testgdf <- geomorph.data.frame(
  shape = pca$x[rownames(pca$x) %in% LS_meta$biosample[LS_meta$group != "C"], 1:n_pc],
  group = LS_meta$group[LS_meta$group != "C"]
)

testregress <- procD.lm(shape ~ group, data = testgdf, RRPP = T); summary(testregress)

# convert shape space
if(mahalanobis_shapespace){
  cat("- Transform to Mahalanobis shape space\n")
  shapespace <- sweep(pca$x[,1:n_pc], MARGIN = 2, STATS = pca$sdev[1:n_pc], FUN = "/")
} else {cat("- Maintain PC space\n"); shapespace <- pca$x[,1:n_pc]}

# separate LS out again
LS_shape <- shapespace[rownames(shapespace) %in% LS_meta$biosample,]

# # visualize
# test <- sweep(LS_shape, MARGIN = 2, STATS = pca$sdev[1:n_pc], FUN = "*") 
# test <- pca$rotation[,1:12] %*% t(test)
# test <- row2array3d(t(test))
# test <- test[,,1] + mshape(gpa$coords)
# test <- tps3d(atlas_mesh, atlas_lms, test); shade3d(test, col = "white")

CD1_shape <- colMeans(LS_shape[LS_meta$group == "C",])
LS1_axis <- colMeans(LS_shape[LS_meta$group == "1",]) - CD1_shape
LS2_axis <- colMeans(LS_shape[LS_meta$group == "2",]) - CD1_shape

# Create data frames to store analysis info.
mutant_axis_angles <- data.frame(matrix(NA, nrow = length(mutant_list), ncol = 2, dimnames = list(mutant_list, c("LS1", "LS2"))))
mutant_test_info <- data.frame(matrix(NA, nrow = length(mutant_list), ncol = 6, dimnames = list(mutant_list, c("Gene", "Control","nControl", "Mutant", "nMutant", "Test"))))

LS <- c("LS1", "LS2")
# For each mouse model, determine controls, calculate axis and similarity measure
for (j in 1:length(mutant_list)){
  # specific group meta
  jmutant <- mutant_meta[mutant_meta$Gene == mutant_list[j],]
  mutant_test_info[j,"Gene"] <- mutant_list[j]
  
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
      # mutant_test_info[j, "Control"] <- paste0(control_shape, collapse = ", ")
      mutant_test_info[j, "Control"] <- paste0(unique(possible_controls$Genotype[possible_controls$Biosample %in% control_shape]), collapse = ", ")
      mutant_test_info[j, "nControl"] <- length(control_shape)
    } else {
      cat("\nNo suitable controls for",mutant_list[j])
    }
  } else { # Sample has controls
    mutant_test_info[j, "Control"] <- paste0(unique(jmutant$Genotype[jmutant$groupfinal == "control"]), collapse = ", ")
    mutant_test_info[j, "nControl"] <- length(jmutant$Genotype[jmutant$groupfinal == "control"])
  }
  
  # Check if mutants exist
  if(length(mutant_shape) == 0){
    cat("\nNo mutants for ", mutant_list[j])
  } else {
    mutant_test_info[j, "Mutant"] <- paste0(unique(jmutant$Genotype[jmutant$groupfinal == "mutant"]), collapse = ", ")
    mutant_test_info[j, "nMutant"] <- length(jmutant$Genotype[jmutant$groupfinal == "mutant"])
  }
  
  control_shape <- na.omit(control_shape)
  mutant_shape <- na.omit(mutant_shape)
  
  # Continue analysis, only if both mutant and controls exist  
  if(length(control_shape) != 0 && length(mutant_shape) != 0){
    
    # Test for group differences in PC scores
    test_lms <- rbind(pca$x[control_shape, 1:15],
                      pca$x[mutant_shape, 1:15])
    group_membership <- c(rep("C", length(control_shape)),
                          rep("M", length(mutant_shape)))
    test_gdf <- geomorph.data.frame(
      shape = test_lms,
      group = group_membership)
    
    test_means <- procD.lm(shape ~ group, data = test_gdf, iter = 1000, RRPP = T)
    mutant_test_info[j,"Test"] <- mutant_axis_angles[j,"Test"] <- test_means$aov.table$`Pr(>F)`[1]
    
    # Calculate axes
    control_shape <- shapespace[rownames(shapespace) %in% control_shape,]
    mutant_shape <- shapespace[rownames(shapespace) %in% mutant_shape,]
    axis <- colMeans(mutant_shape) - colMeans(control_shape)
    
    # Calculate phenotypic similarity via cosine similarity or correlation
    for(i in 1:length(LS)){
      if(use_cosangle){
        mutant_axis_angles[j,LS[i]] <- cos(angle.calc(get0(paste0(LS[i], "_axis")), axis))
      } else {
        mutant_axis_angles[j,LS[i]] <- cor(get0(paste0(LS[i], "_axis")), axis)
      }
    }
  }
}

# Remove NAs - these are ones with insufficient controls or mutants
mutant_axis_angles <- na.omit(mutant_axis_angles)
# Filter other tables to match
mutant_test_info <- mutant_test_info[rownames(mutant_test_info) %in% rownames(mutant_axis_angles),]
# Save res from testing shape differences
write.csv(mutant_test_info, paste0(results_path, "/mutant_test_info.csv"), row.names = F)

# Put together more comprehensive table for results and plotting
mutant_axis_angles <- cbind(mutant_axis_angles, project = mutant_meta$Dataset[match(rownames(mutant_axis_angles), mutant_meta$Gene)])

mutant_axis_angles <- cbind(mutant_axis_angles,
                            data.frame(
                              group = mutant_class$Chondro[match(mutant_axis_angles$project, mutant_class$Dataset)],
                              dataset = mutant_class$Type[match(mutant_axis_angles$project, mutant_class$Dataset)]
                            ))

# Change some factors
mutant_axis_angles$dataset[mutant_axis_angles$dataset == "chondrogenesis"] <- "endochondral ossification"
mutant_axis_angles$gene <- rownames(mutant_axis_angles)
mutant_axis_angles$dataset[ifelse(substr(mutant_axis_angles$dataset, 1,2) != substr(toupper(mutant_axis_angles$dataset), 1, 2), T, F)] <- stringr::str_to_title(mutant_axis_angles$dataset[ifelse(substr(mutant_axis_angles$dataset, 1,2) != substr(toupper(mutant_axis_angles$dataset), 1, 2), T, F)])

# Subset for mutants > pval_cutoff before hypothesis testing
mutant_axis_angles <- mutant_axis_angles[ifelse(mutant_axis_angles$Test <= pval_cutoff, T, F),]

# hypothesis test group assignment
mutant_axis_angles$permtest <- ifelse(mutant_axis_angles$group == "Y", "A", "B")

# one-tailed two-sample permutation test
temp_test <- mutant_axis_angles
LS1_permtest <- perm::permTS(abs(temp_test$LS1[temp_test$permtest == "A"]), abs(temp_test$LS1[temp_test$permtest == "B"]),
                             method = "exact.mc", p.conf.level = 0.05, nmc = 10000,
                             alternative = "greater")
LS2_permtest <- perm::permTS(abs(temp_test$LS2[temp_test$permtest == "A"]), abs(temp_test$LS2[temp_test$permtest == "B"]),
                             method = "exact.mc", p.conf.level = 0.05, nmc = 10000,
                             alternative = "greater")

# Perm test results
print(LS1_permtest$p.value) # p = 0.003
print(LS2_permtest$p.value) # p = 0.122

# Create bar graph
mutant_axis_angles$labels <- ifelse(mutant_axis_angles$group == "Y", "","*")
# Rename to include genotypes
mutant_axis_angles$gene <- mutant_test_info$Mutant[match(mutant_axis_angles$gene, mutant_test_info$Gene)]
mutant_axis_angles["Hras","gene"] <- "Hras-/-"

mytheme <- theme_light() +  theme(text = element_text(size = 7),
                                  axis.text.x = element_text(angle = 45),
                                  # axis.text.y = element_blank(),
                                  axis.title.x = element_blank(),
                                  # axis.title.y = element_blank(),
                                  legend.box.background = element_rect(colour = theme_light()$panel.border$colour, linewidth = 0.25),
                                  legend.box.margin = margin(1, 1, 1, 1),
                                  legend.position = "bottom",
                                  # legend.justification = "left",
                                  legend.direction = "vertical",
                                  legend.title=element_blank(),
                                  # panel.grid.major = element_blank(),
                                  # panel.grid.minor = element_blank(),
                                  plot.margin = unit(c(1,2,1,2), "mm"),
                                  plot.title = element_text(hjust = 0.5, size = 7),
                                  panel.grid.major = element_blank(),
                                  panel.grid.minor = element_blank()
                                  )

colpalette <-c("#d4aaaa", "#6e0505",  "#a65f12",  "#d5a700",  "#445426",  "#9aab77",  "#6080b0",  "#052748")

a <- ggplot(data = mutant_axis_angles, aes(x = reorder(gene, -abs(LS1)), y = LS1, fill = dataset)) +
  geom_col(width = 0.7) +
  scale_fill_manual(values = scales::alpha(colpalette, 0.8)) +
  geom_text(aes(label = labels), vjust = 0.8, size = 3) +
  scale_x_discrete(position = "top") + 
  scale_y_continuous(labels = scales::label_number(accuracy = 0.1)) +
  mytheme + theme(axis.text.x = element_text(hjust=0, vjust = 0))

b <- ggplot(data = mutant_axis_angles, aes(x = reorder(gene, -abs(LS2)), y = LS2, fill = dataset)) +
  geom_col(width = 0.7) +
  scale_fill_manual(values = scales::alpha(colpalette, 0.8)) +
  geom_text(aes(label = labels), vjust = 0.8, size = 3) +
  scale_y_continuous(labels = scales::label_number(accuracy = 0.1)) + 
  mytheme + theme(axis.text.x = element_text(hjust=1, vjust = 1))

c <- ggarrange(a, b, ncol = 1, common.legend = T, legend = "bottom") + theme(plot.margin = unit(c(0.5,0.5,0.5,0), "cm"), legend.spacing.x = unit(1.0, 'cm')); print(c)

ggsave(paste0(results_path, "/similarity_plots.pdf"), c, width=180, height=150, units="mm", dpi = 300)

# png("Images_MusmorphMutants/similarity_plots.png", width = 10, height = 6, units = "in", res = 300)
# pdf(paste0(results_path, "/similarity_plots.pdf"), width = 20, height = 10)
# print(c)
# dev.off()

# save workspace for morph visualization
save(list = ls(), file = paste0(data_path, "/LS_vs_MusMorph_results.Rdata"))
