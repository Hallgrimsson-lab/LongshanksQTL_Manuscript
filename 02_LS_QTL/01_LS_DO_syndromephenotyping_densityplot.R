# Plot histogram

plot.df <- data.frame(
  Scores = c(pheno, LS_pheno),
  Group = meta$group
)

# These are the Longshanks colours (Rolian Lab)
LS_colour <- ifelse(LS_input == "LS1", "#2166AC", "#B6202F")

pdf(file = paste0(results_path, "/Score_Density_Plot.pdf"), height = 2.5, width = 8)
ggplot(data = plot.df) + geom_density(aes(x = Scores, fill = Group), alpha = 0.8, color = NA) + #, after_stat(count)
  scale_fill_manual(values=c("grey", LS_colour), labels = c("DO", LS_input)) +
  # stat_density(geom="line") +
  theme_light() +
  scale_x_continuous(breaks = scales::pretty_breaks(n = 10), limits = c(-0.9, 0.9)) +  #range(c_pheno)*1.2)
  theme(
    axis.text.y = element_blank(),
    axis.ticks.y = element_blank(),
    axis.ticks.x = element_blank(),
    axis.title.y = element_blank(),
    axis.title.x = element_blank(),
    axis.line.x = element_line(color = "darkgrey",size = 0.2),
    axis.text.x.top = element_text(vjust = 0),
    legend.position = "none",
    # legend.position = c(0.2, 0.5),
    # legend.box.background = element_rect(color = "grey70"),
    # legend.box.margin = margin(6, 10, 6, 6),
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    panel.border = element_blank())
dev.off()

# Get Legend
plot.df <- data.frame(
  Scores = rep(c(0,1),6),
  Group = c("DO", "LS1", "LS2")
)

legen <- get_legend(ggplot(data = plot.df) + geom_density(aes(x = Scores, fill = Group), alpha = 0.8, color = NA) + #, after_stat(count)
                      scale_fill_manual(values=c("grey", "#2166AC", "#B6202F"), labels = c("DO", "LS1", "LS2")) +
                      theme_light() +
                      scale_x_continuous(breaks = scales::pretty_breaks(n = 10), limits = c(-0.9, 0.9)) +  #range(c_pheno)*1.2)
                      theme(
                        legend.box.background = element_rect(color = "grey70"),
                        legend.box.margin = margin(6, 10, 6, 6)))

pdf(file = paste0(results_path, "/Score_Density_legend.pdf"), width = 3.5, height = 3.5)
as_ggplot(legen)
dev.off()

# to here