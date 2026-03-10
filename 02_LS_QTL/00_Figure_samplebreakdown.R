rm(list = ls())

rm(list = setdiff(ls(), c("atlas_mesh", "atlas_lms"))) # remove everything but atlas to save computation time
wd <- dirname(rstudioapi::getSourceEditorContext()$path); setwd(wd)

library(ggplot2)
library(ggrounded)
library(ggridges)
library(patchwork)
library(dplyr)
library(ggridges)

# Set up paths
data_path <- paste0(dirname(wd),"/Data")
misc_path <- "REPLACE_PATH_HERE" # path to my scripts and functions
results_path <- paste0(wd, "/Results")

DO_lms <- readRDS(paste0(data_path, "/DO_lms_cleaned.rds"))
DO_meta <- readRDS(paste0(data_path, "/DO_meta_cleaned.rds"))

LS_lms <- readRDS(paste0(data_path, "/LS_lms_cleaned.rds"))
LS_meta <- readRDS(paste0(data_path, "/LS_meta_cleaned.rds"))

# get rid of na and xo females
DO_meta <- DO_meta[-which(DO_meta$sex == "XO_F"),]
DO_meta[is.na(DO_meta$sex),"sex"] <- "F" # X133 does not have sex but it seems to be F
DO_lms <- DO_lms[,, dimnames(DO_lms)[[3]] %in% DO_meta$PipelineIDs_NEW]
DO_meta$ngen <- factor(DO_meta$ngen)

LS_meta <- LS_meta %>%
  mutate(group = recode(group,
                        "C" = "CTL",
                        "1" = "LS1",
                        "2" = "LS2"))

theme_set(theme_light())

my_theme <- theme_light() + theme(
  # axis.title.y = element_blank(),
  axis.title.x = element_text(margin = margin(t = 10)),
  axis.title.y = element_text(margin = margin(r = 10)),
  legend.position = "none",
  legend.title = element_blank(),
  plot.title = element_text(hjust = 0, margin = margin(b = 10), size = 7),
  text = element_text(size = 7),
  strip.text.x = element_blank(),
  # axis.title.y = element_blank()
  # axis.text.y = element_blank()
  panel.grid.major.x = element_blank(),
  panel.grid.minor.x = element_blank()
)

do_plot <- ggplot(DO_meta, aes(x = age, y = ngen, fill = sex, colour = sex, height = ..count..)) +
  geom_density_ridges(stat = "density", bw = 5, alpha = 0.5,
                      rel_min_height = 0.01) +
  scale_fill_manual(values=c("#B6202F", "#2166AC")) +
  scale_color_manual(values= scales::alpha(c("#B6202F", "#2166AC"), 0.4)) +
  scale_y_discrete(expand = expansion(add = c(0.2, 1.1)))+
  ylab("Generation number (F#)") +
  xlab("Age (days post-natal)") + 
  ggtitle("    Diversity Outbred mice") +
  my_theme + 
  theme(axis.title.y = element_text(margin = margin(t = 0, r = 10, b = 0, l = 0)),
        axis.title.x = element_text(margin = margin(t = 10, r = 0, b = 0, l = 0)),
        legend.position = "none",
        legend.box.background = element_rect(colour = theme_light()$panel.border$colour, linewidth = 0.5),
        legend.margin = margin(10, 10, 10, 10)
        );print(do_plot)

# Longshanks figures by group and sex
ls_plot <- ggplot(LS_meta, aes(x = group, fill = sex, colour = sex)) +
  geom_bar_rounded(alpha = 0.5, position = position_dodge(width = 0.5), width = 0.8) +
  scale_fill_manual(values=c("#B6202F", "#2166AC")) +
  scale_color_manual(values= scales::alpha(c("#B6202F", "#2166AC"), 0.4)) +
  ylim(0, 40) +
  # xlab("Group") +
  ylab("Count (#)") +
  ggtitle("    Longshanks mice") + 
  my_theme +
  theme(
        axis.title.x = element_blank(),
        # axis.title.x = element_text(margin = margin(t = 10)),
        # axis.title.y = element_text(margin = margin(r = 10)),
        legend.position = "none",
        legend.title = element_blank()
        );print(ls_plot)

# png(file = paste0(results_path), width = 8, height = 3.5, units = "in", res = 300)
# pdf(file = "Images/samplebreakdown/sample.pdf", width = 8, height = 3.5)
# mouse_combined <- do_plot + ls_plot + plot_layout(widths = c(4.5,1))
# print(mouse_combined)
# dev.off()

# HUMAN
wd <- dirname(rstudioapi::getSourceEditorContext()$path)
setwd(wd)

# Set up paths
data_path <- paste0(dirname(wd),"/Data/")
misc_path <- "/home/kristen/Documents/bhlab_misc/" # path to my scripts and functions
storage4 <- "/mnt/Storage4/FaceBase_3/Data/"
output <- paste0("Results/MGP_LS/")

load(paste0(data_path, "PCspace_Wsyndromes.Rdata"))

# ALL shapes as PC scores
corr_shapes

total_cov <- rbind(cov, cov_syndromic)
total_cov <- total_cov %>%
  dplyr::select(Image_Name, Sex, Age, Syndrome)

# recode, if not Unaffected unrelated, then syndromic
total_cov$Group <- ifelse(total_cov$Syndrome == "Unaffected Unrelated", "Unaffected", "Syndromic")
total_cov$Sex <- factor(total_cov$Sex)

age_sex <- ggplot(total_cov, aes(x = Age, y = Group, fill = Sex, colour = Sex, height = ..count..)) +
  geom_density_ridges(stat = "density", bw = 5, alpha = 0.5, scale = 0.8) +
  scale_fill_manual(values=c("#B6202F", "#2166AC")) +
  scale_color_manual(values= scales::alpha(c("#B6202F", "#2166AC"), 0.4)) +
  scale_y_discrete(expand = expansion(add = c(0.2, 1.1)))+
  ylab("Group") +
  xlab("Age (years)") + 
  ggtitle("    Human participants") + 
  my_theme + theme(
    # axis.title.y = element_blank(),
    axis.text.y = element_text(angle = 90, hjust = 0)); print(age_sex)

combined <- ggpubr::ggarrange(ls_plot, age_sex, heights = c(1.5, 2.5), nrow = 2)
combined <- ggpubr::ggarrange(do_plot, combined, ncol = 2); combined

legend <- ggpubr::get_legend(do_plot + theme(legend.position = "top"))
comb <- ggpubr::ggarrange(combined, legend, heights= c(9,1), ncol = 1)

# png(file = paste0(output, "Sample_breakdown.png"), width = 8, height = 5, units = "in", res = 300)
# pdf(file = paste0("merged_sample_breakdown.pdf"), width = 8, height = 7)
# combined
# dev.off()

ggsave("merged_sample_breakdown.pdf",comb, width=180, height=160, units="mm", dpi = 300)


# #########################
# 
# # plot landmarks
# 
# Load atlas and plotting tools
# source("REPLACE_PATH_HERE.R")
# source("REPLACE_PATH_HERE.R")

# views <- c("frontview", "sideview", "angleview")
# 
# while (rgl.cur() > 0) {close3d()}
# open3d()
# par3d(windowRect = c(0, 0, 2500, 2500))
# shade3d(atlas, col = "white", specular = 1, alpha = 0.8)
# plot3d(t(atlas$vb[1:3,]), add = T, size = 10)
# for(j in 1:length(views)){
#   view3d(userMatrix = get0(views[j]))
#   rgl.snapshot(paste0(output, "atlas_", views[j], ".png"))
# }
# close3d()


