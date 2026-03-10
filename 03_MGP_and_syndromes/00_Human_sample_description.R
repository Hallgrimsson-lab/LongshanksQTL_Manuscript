rm(list = ls())
library(ggplot2); library(ggrounded)

wd <- dirname(rstudioapi::getSourceEditorContext()$path)
setwd(wd)

# Set up paths
data_path <- paste0(dirname(wd),"/Data/")
misc_path <- "REPLACE_PATH_HERE" # path to my scripts and functions
storage4 <- "REPLACE_PATH_HERE"
output <- paste0("Results/MGP_LS/")

load(paste0(data_path, "PCspace_Wsyndromes.Rdata"))

# ALL shapes as PC scores
corr_shapes

total_cov <- rbind(cov, cov_syndromic)
total_cov <- total_cov %>%
  select(Image_Name, Sex, Age, Syndrome)

# recode, if not Unaffected unrelated, then syndromic
total_cov$Group <- ifelse(total_cov$Syndrome == "Unaffected Unrelated", "Unaffected", "Syndromic")

total_cov$Sex <- factor(total_cov$Sex)

my_theme <- theme_light() + theme(
  # axis.title.y = element_blank(),
  axis.title.x = element_text(margin = margin(t = 10)),
  axis.title.y = element_text(margin = margin(r = 10)),
  # legend.position = "none",
  legend.title = element_blank(),
  plot.title = element_text(hjust = 0.5, margin = margin(b = 10)),
  # text = element_text(size = 12),
  strip.text.x = element_blank()
  # axis.title.y = element_blank()
  # axis.text.y = element_blank()
)

sex <- ggplot(total_cov, aes(x = Sex, fill = Group, colour = Group)) +
  geom_bar_rounded(alpha = 0.5, position = "stack", width = 0.8) +
  scale_fill_manual(values=c("#B6202F", "#2166AC")) +
  scale_color_manual(values= scales::alpha(c("#B6202F", "#2166AC"), 0.4)) +
  # ggtitle("Sex") +
  # facet_wrap(~Group) + 
  ylab("Count (#)") +
  my_theme;print(sex)

age <- ggplot(total_cov, aes(x = Age, fill = Group, colour = Group)) +
  geom_density(alpha = 0.5) +
  scale_fill_manual(values=c("#B6202F", "#2166AC")) +
  scale_color_manual(values= scales::alpha(c("#B6202F", "#2166AC"), 0.4)) +
  my_theme + theme(
    axis.title.y = element_blank(),
    axis.text.y = element_blank()
  );print(age)

combined <- ggpubr::ggarrange(sex, age, common.legend = T, legend = "right", widths = c(1,3))
mouse_combined <- ggpubr::ggarrange(do_plot, ls_plot, widths = c(2.5,1.5)); print(mouse_combined)
ggpubr::ggarrange(mouse_combined, combined, ncol = 1)

# png(file = paste0(output, "Sample_breakdown.png"), width = 8, height = 5, units = "in", res = 300)
pdf(file = paste0(output, "Sample_breakdown.pdf"), width = 8, height = 7)
ggpubr::ggarrange(mouse_combined, combined, ncol = 1)
dev.off()

ggpubr::ggarrange(mouse_combined, combined, ncol = 1)

#########################

# plot landmarks

# Load atlas and viewing angles
source("REPLACE_PATH_HERE")
load("REPLACE_PATH_HERE")
views <- c("frontview", "sideview", "angleview")

while (rgl.cur() > 0) {close3d()}
open3d()
par3d(windowRect = c(0, 0, 2500, 2500))
shade3d(atlas, col = "white", specular = 1, alpha = 0.8)
plot3d(t(atlas$vb[1:3,]), add = T, size = 10)
  for(j in 1:length(views)){
    view3d(userMatrix = get0(views[j]))
    rgl.snapshot(paste0(output, "atlas_", views[j], ".png"))
  }
close3d()


