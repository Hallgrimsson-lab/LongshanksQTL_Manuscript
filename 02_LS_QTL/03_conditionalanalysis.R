
library(stringr)
library(dplyr)

# Runs on the results of 4_genomescan.R

# Tests independence of peaks that are on the same chromosome
# i.e. If the marker with the highest LOD score is included as a covariate, do the other peaks still persist?

# chromosomes to test
dupchr <- as.factor(unique(peaks$chr[duplicated(peaks$chr)]))

# Get functions to query SNPs around the marker
query_variants <- create_variant_query_func(paste0(data_path, "/databases/cc_variants.sqlite"))

# Get physical map
pmap <- cross$pmap

# make object to store results after merging peaks
peaks_new <- setNames(data.frame(matrix(ncol = ncol(peaks), nrow = 0)), colnames(peaks))

# add peaks that are not on duplicate chromosomes
peaks_new <- rbind(peaks_new, peaks[!peaks$chr %in% dupchr,])
peaks_new <- cbind(peaks_new, CA_merged = NA)

ichr <- dupchr[2]

# save(list = ls(), file = "~/Desktop/Conditional_Analysis/globalenvironment.Rdata")

# for every chromosome that has multiple peaks, run CA using the peak with the highest LOD (named hulk)
for (ichr in dupchr){
  cat("- Conditional analysis of chr", ichr, "\n")
  # Grab markers that are on the chromosome we are testing
  peaks_test <- peaks[peaks$chr %in% ichr,]
  
  # Take the marker with the highest lod score
  hulk <- peaks_test[which.max(peaks_test$lod),]

  # Grab support interval in pmap for that marker
  min <- pmap[[hulk$chr]][which(gmap[[hulk$chr]] == hulk$ci_lo)][1]
  max <- pmap[[hulk$chr]][which(gmap[[hulk$chr]] == hulk$ci_hi)][1]
  
  # Find the most significant SNP for that interval
  cat("-- scanning chromosome for SNP with the highest LOD score\n")
  out_snps <- scan1snps(apr, pmap, pheno, kinship_loco[[hulk$chr]], # does out_snps take pmap or gmap ?!?!
                        Xcovar = Xcovs,
                        addcovar = covs,
                        query_func=query_variants, 
                        chr= hulk$chr,
                        start=min, end=max,
                        keep_all_snps=TRUE,
                        cores = 0)
  
  hulk_SNP <- out_snps$snpinfo[which(out_snps$snpinfo$snp == rownames(out_snps$lod)[which.max(out_snps$lod)]),]
  
  # calculate SNP probs for that SNP
  hulk_SNP <- index_snps(pmap, hulk_SNP)
  hulk_SNP_pr <- genoprob_to_snpprob(apr, hulk_SNP)
  hulkpr <- as.data.frame(hulk_SNP_pr[[as.character(hulk$chr)]])
  
  # Index peaks for NOT hulk
  index <- which(peaks_test$marker != hulk$marker)
  
  # Remove the hulk marker from the apr
  apr_hulk <- apr
  apr_hulk[[hulk$chr]] <- apr_hulk[[hulk$chr]][,,setdiff(dimnames(apr[[hulk$chr]])[[3]], c(hulk$marker))]
  
  # merge covariates and hulkpr
  hulkpr$names <- rownames(hulkpr)
  covs_temp <- cbind(data.frame(names = rownames(covs)), covs)
  hulk_covs <- left_join(hulkpr, covs_temp, by = "names")
  rownames(hulk_covs) <- hulk_covs$names
  hulk_covs$names <- NULL
  rm(covs_temp)
  
  # Redo genome scan without lead highest LOD marker
  cat("-- rescanning genome\n")
  out_hulk <- scan1(genoprobs = apr_hulk,
                   pheno = pheno,
                   kinship = kinship_loco,
                   addcovar = hulk_covs,
                   # Xcovar = Xcovs, # Katz: you don't need sex as an X covariate because sex is in the additive covariate df
                   model = "normal", # normal = least squares (a linear regression model); binary = logistic regression
                   cores = 0
                   )
  
  plot1 <- ggplot_scan1(out, gmap, chr = ichr) # to get y limits
  before <- qtl2_plot(plot_function = "ggplot_scan1", object=out, map = gmap, lwd = 0.5, chr=ichr, col = "grey10",
            hline = alpha_low, vline = peaks_test$pos[peaks_test$pos != hulk$pos], legend = "none", ylab = NULL, 
            ylim = ggplot_build(plot1)$layout$panel_params[[1]]$y.range,
            chrName = "Chr",
            )
  after <- qtl2_plot(plot_function = "ggplot_scan1", object=out_hulk, map = gmap, lwd = 0.5, chr=ichr, col = "#BA2833",
            hline = alpha_low, vline = peaks_test$pos[peaks_test$pos != hulk$pos], legend = "none", ylab = NULL, chrName = "Conditioned Chr",
            ylim = ggplot_build(plot1)$layout$panel_params[[1]]$y.range
            )
  ggsave(filename = paste0(results_path, "/ConditionalAnalysis_chr", ichr, ".pdf"), plot = ggpubr::ggarrange (before, after), width = 180, height = 66, units = "mm")
  
  # Create new column to score LOD scores after CA
  peaks_test$CA_lod <- NA
  
  # Store the hulk marker and mark it as 100
    # used a dummy 100 to keep the vector as numeric
  peaks_test$CA_lod[!1:nrow(peaks_test) %in% index] <- 100
  
  # For all of the peaks, store the LOD score
  for(i in index){
    peaks_test$CA_lod[i] <- out_hulk[as.character(rownames(out_hulk)) == peaks_test$marker[i]]}

  # If LOD < alpha_low, then merge and expand lead SNP support intervals
  if(any(ifelse(peaks_test$CA_lod[index] < rep(alpha_low, length(index)),T,F))){
    # mark hulk as merged
    hulk <- cbind(hulk, CA_merged = T)
    
    # Take the lowest and highest interval limits
    hulk$ci_lo <- min(peaks_test[peaks_test$CA_lod < rep(alpha_low, nrow(peaks_test)),]$ci_lo)
    hulk$ci_hi <- max(peaks_test[peaks_test$CA_lod < rep(alpha_low, nrow(peaks_test)),]$ci_hi)
    peaks_new <- rbind(peaks_new,
                     hulk)
}
  
  # Store new peaks
   # merged support interval
                     
  # Store which peaks were not merged
  if(any(ifelse(peaks_test$CA_lod[index] > rep(alpha_low, length(index)),T,F))){
    nothulk <- peaks_test[ifelse(peaks_test$CA_lod[index] > alpha_low,T,F),]
    nothulk$CA_lod <- NULL
    nothulk <- cbind(nothulk, CA_merged = F)
    hulk <- cbind(hulk, CA_merged = F)
    peaks_new <- rbind(peaks_new,
                       nothulk) # peaks that are not merged
  }
}

# remove files that are no longer needed
rm(list = c(ls(pattern = "hulk"), "index", "ichr", "i", "peaks_test"))

