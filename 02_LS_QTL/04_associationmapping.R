suppressWarnings(rm(list = c(ls(pattern = "ChIP"), ls(pattern = "ATAC"), ls(pattern = "db"), ls(pattern = "df"))))

library(stringr)
library(qtl2)
library(biomaRt)
library(dplyr)
library(ggplot2)
library(rtracklayer)
library(sqldf)
library(GenomicRanges)

# NOTE: Association mapping for significant markers from 4_genomescan.R

# Get physical map
pmap <- cross$pmap

# Makes sure peaks are in order
rownames(peaks) <- NULL

#########################################################################################

# Set up for coding regions

query_variants <- create_variant_query_func(paste0(data_path, "/databases/cc_variants.sqlite"))
query_genes <- create_gene_query_func(paste0(data_path, "/databases/mouse_genes_mgi.sqlite"))

# Inputes all known SNPs within the peak's support interval
# Chooses the lead SNP and finds the closest gene to that SNP (or the gene that the SNP is within)

# Prepare data frame for genes
GENES_FINAL <- data.frame(
  LOD_peak = 1:nrow(peaks),
  LOD_score = peaks$lod,
  chr = peaks$chr,
  interval = paste0(peaks$ci_lo, "-", peaks$ci_hi),
  lead_SNP = NA,
  lead_SNP_pos = NA,
  closest_gene = NA,
  lead_SNP_to_closest_gene = NA,
  mgi_id = NA,
  ensembl_id = NA,
  all_genes = NA
)

#########################################################################################

# Start mapping!

# Use support intervals to determine the lead SNP
# For fine mapping, I look for genetic elements in a smaller region (+/- 0.5 Mbps)

i <- 1

for (i in 1:nrow(peaks)) {
#### loop ####
  cat(paste0("- Peak ", i, "\n"))
  
  # grab support interval in pmap/Mbps
  min <- pmap[[peaks$chr[i]]][which(gmap[[peaks$chr[i]]] == peaks$ci_lo[i])][1]
  max <- pmap[[peaks$chr[i]]][which(gmap[[peaks$chr[i]]] == peaks$ci_hi[i])][1]
  
  # store
  GENES_FINAL$interval[i] <- paste(round(min, digits = 2), "-", round(max, digits = 2))
  
  # biallelic scan with SNPs within support interval
  cat("-- scanning SNPs\n")
  out_snps <- scan1snps(apr, pmap, pheno, kinship_loco[[peaks$chr[i]]],
                        Xcovar = Xcovs,
                        addcovar = covs,
                        query_func=query_variants,
                        chr= peaks$chr[i],
                        start=min, end=max,
                        keep_all_snps=TRUE,
                        cores = 0)
  
  # Query lead SNP(s)
  top <- top_snps(out_snps$lod, out_snps$snpinfo)
  top <- top[which(top$lod == max(top$lod)),]
  
  # Record the range of the SNPs
  top_gr <- GRanges(seqnames = paste0("chr", unique(top$chr)),
                    ranges = IRanges(start = min(top$pos)*10^6, end = max(top$pos)*10^6))

  # If there are multiple, take the SNP in the center
  if(nrow(top) > 1){
    top <- top[which(abs(top$pos - ((min(top$pos)+max(top$pos))/2)) == min(abs(top$pos - ((min(top$pos)+max(top$pos))/2)))),][1,]
  }
  
  # Record the lead SNP
  GENES_FINAL$lead_SNP[i] <- top$snp
  GENES_FINAL$lead_SNP_pos[i] <- top$pos
  
  # Redefine min and max to +/- 0.5 Mbp for fine mapping
  min <- top$pos - 0.5
  max <- top$pos + 0.5
  
  # Grab snps for new range too
  out_snps <- scan1snps(apr, pmap, pheno, kinship_loco[[peaks$chr[i]]],
                        Xcovar = Xcovs,
                        addcovar = covs,
                        query_func=query_variants,
                        chr= peaks$chr[i],
                        start=min, end=max,
                        keep_all_snps=TRUE,
                        cores = 0)
  
  # Create empty data frame
  genes <- data.frame()

  # Increase min and max until we find a protein-coding gene that is within the range specified
  while(nrow(genes) == 0){
      # query genes within that interval
      cat("-- querying genes\n")
      genes <- query_genes(peaks$chr[i], min, max)

      # Filter to only protein-coding genes
      genes <- genes[genes$mgi_type == "protein coding gene",]

      if(nrow(genes) == 0){
        min <- min - 0.05
        max <- max + 0.05
      }
  }

  # MAPPING PROTEIN CODING GENES
  # Use GRanges instead
  if(nrow(genes) >= 1){
    
    # Get sequence ranges for each gene in interval
    genes_gr <- GRanges(
      seqnames = paste0("chr", genes$chr),
      ranges = IRanges(start = genes$start*(10^6), end = genes$stop*(10^6), name = genes$Name)
    )
    
    # Find overlap
    top_gene <- subjectHits(findOverlaps(top_gr@ranges, genes_gr@ranges))
    
    # If there are no hits, look for the nearest
    if(length(top_gene)==0){
      top_gene <- unique(nearest(top_gr@ranges, genes_gr@ranges))
      # record position of cCRE to top_range
      GENES_FINAL$lead_SNP_to_closest_gene[i] <- "noncoding"
    } else {
      GENES_FINAL$lead_SNP_to_closest_gene[i] <- "coding"
    }
    top_gene <- genes[top_gene,]
    
    # Code converges here
    if (nrow(top_gene) == 1){
      cat("-- mapped gene successfully\n")
      GENES_FINAL$closest_gene[i] <- top_gene$Name
      GENES_FINAL$mgi_id[i] <- top_gene$gene_id
      GENES_FINAL$ensembl_id[i] <- str_extract(top_gene$Dbxref, "ENSMUSG[0-9]+")
    } else {
      cat("-- failed to map gene: ", nrow(top_gene), " detected\n")
    }
  }
  
  # map genes within +/-1 Mbps of lead SNP
  all_genes <- query_genes(peaks$chr[i], top$pos - 1, top$pos + 1)
  all_genes <- all_genes[all_genes$mgi_type == "protein coding gene",]
  all_genes <- all_genes[!stringr::str_detect(all_genes$Name, "Rik"),]
  all_genes <- all_genes[!stringr::str_detect(all_genes$Name, "Gm"),]
  
  GENES_FINAL$all_genes[i] <- paste(all_genes$Name, collapse = ", ")
  
  ### PLOT
  min <- top$pos - 1
  max <- top$pos + 1
  
  cat("-- querying genes\n")
  genes_plot <- query_genes(peaks$chr[i], min, max)
  
  # Filter to only protein-coding genes
  genes_plot <- genes_plot[genes_plot$mgi_type == "protein coding gene",]

  # Grab Snps for +/- 1 Mbp range
  out_snps <- scan1snps(apr, pmap, pheno, kinship_loco[[peaks$chr[i]]],
                        Xcovar = Xcovs,
                        addcovar = covs,
                        query_func=query_variants,
                        chr= peaks$chr[i],
                        start=min, end=max,
                        keep_all_snps=TRUE,
                        cores = 0)

  cat("-- plotting peak\n")
  pdf(paste0(results_path, "/SNP_association_peak", i, ".pdf"), width = 7.5, height = 7)
plot_snpasso(scan1output = out_snps$lod, snpinfo = out_snps$snpinfo, genes = genes_plot, col_hilit = "red", drop_hilit = 0)
  dev.off()
}
  # } else {
  #   cat("-- plotting peak\n")
  #   png(paste0(results_path, "/SNP_association_peak", i, ".png"), width = 10, height = 8, units = "in", res = 200)
  #   plot(out_snps$lod, out_snps$snpinfo, drop_hilit=.01, genes=genes, sdp_panel = F)
  #   dev.off()


  #### loop end ####
# }

#########################################################################################

# # write a csv or append if already exists
# GENES_FINAL <- cbind(parameters, GENES_FINAL)
# 
# if(!file.exists("gene_list.csv")){
#   write.table(GENES_FINAL, "gene_list.csv", sep = ",", row.names = F)
# } else {
#   write.table(GENES_FINAL, "gene_list.csv", sep = ",", append = TRUE,
#               col.names = F, row.names = F)
# }



# 
