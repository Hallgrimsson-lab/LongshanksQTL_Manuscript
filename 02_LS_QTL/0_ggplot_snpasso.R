# basic wrapper for qtl2ggplot plots

qtl2_plot = function(plot_function, object, map, object2 = NULL, peaks = NULL, border_colours = NULL, col = CCcolors, lwd = 0.5, vline = NULL, hline = NULL, legend = NULL, ...){
  require(qtl2ggplot)
  
  plot_function = get(plot_function)
  p <- plot_function(object = object, map = map, lwd = lwd, col = col, ...)
  
  if(is.null(border_colours))
    border_colours = "grey30"
  
  p <- p + theme_light() + theme(#legend.position = "none",
    axis.title.x = element_blank(),
    strip.background = element_rect(fill= border_colours),
    strip.text = element_text(face="bold", size=7),
    panel.border = element_rect(colour = border_colours),
    text = element_text(size = 7),
    # legend info
    legend.title = element_blank(),
    legend.background = element_rect(colour = border_colours, linewidth = 0.3)
  ) + 
    guides(color = guide_legend(ncol = 4)) # +
    # # If needed to adjust y axis breaks
    # scale_y_continuous(limits = c(0, 9), breaks = seq(0, 8, 2))
  
  # Add vline for LOD peak position
  if(!is.null(peaks)){
    # Extract peak position
    # map2 <- unlist(unname(gmap))
    # peak_pos <- map2[names(which.max(out[names(map2),]))]
    peak_pos <- peaks$pos[peaks$chr == names(map)]
    
    p <- p + ggplot2::geom_vline(xintercept = peak_pos, 
                                 linetype = 2, col = border_colours)
  }
  
  # Add vline
  if(!is.null(vline)){
    p <- p + ggplot2::geom_vline(xintercept = vline, 
                                 linetype = 3, col = border_colours, alpha = 0.5)
  }
  
  if(!is.null(hline)){
    p <- p + ggplot2::geom_hline(yintercept = hline, 
                                 linetype = 3, col = border_colours)
  }
  
  if(legend == "none"){
    p <- p + theme(legend.position = "none")
  }
  
  return(print(p))
}

#### function wrapper for 2 panel: SNP-based lod scores and gene tracks

qtl2_plot(plot_function = "ggplot_snpasso", scan1output = out_snps$lod, snpinfo = out_snps$snpinfo)

plot_qtl2_snpasso <- function(out_snps){
  data.frame(snp_lods)
  out_snps$lod
  
  
  ggplot(d)
}





