
#--------- Load data
# = Import DE results
get_deg <- function(res_name, rdata){
  # Temp environment
  env <- new.env()
  # Load DE analysis results
  load(rdata, envir = env)
  
  # Extract result
  res <- env[[res_name]]
  
  return(res)
}

#--------- Rank data
# = DESeq2 results ranking: sign(log2FC)*(-log10(pvalue))
rank_deseq <- function(res, g_id){
  ranked <- res %>% filter(!is.na(pvalue)) %>%
    # Calculate rank metric
    mutate(rank_metric = -log10(pvalue) * sign(log2FoldChange)) %>% 
    # Sort in descending order
    arrange(desc(rank_metric)) %>% 
    # Extract ranked gene list
    pull(rank_metric, {{g_id}})
  return(ranked)
}

# -------- Gene set enrichment analysis
# Run GSEA and return only significant GO terms
run_gsea <- function(GOlist, ranked_gene_list, if_sig = TRUE){
  # Run GSEA, ignore GO terms with < 5 and > 500 genes
  gsea <- fgsea(GOlist, ranked_gene_list, 
                eps = 0.0, # more accurate estimation of p-values (default: 1e-10)
                minSize = 5, maxSize = 500)
  
  # Return only significantly enriched terms
  if (if_sig) {gsea <- gsea %>% filter(padj < 0.05)}
  return(gsea)
}


# --------- Extend GO results (term annotation, -log10FDR)
# Extend GSEA results
mod_path_res <- function(gsea_res_path){
  # Add -log10 transformed FDR values
  gsea_res_path$log10FDR <- -log10(gsea_res_path$padj)
  
  # Tidy the text in the ‘pathway’ column: remove 'KEGG' prefix from pathway names
  gsea_res_path$pathway <- gsub("KEGG_", "", gsea_res_path$pathway)
  
  # Remove 'REACTOME' prefix from pathway names
  gsea_res_path$pathway <- gsub("REACTOME_", "", gsea_res_path$pathway)
  
  # remove underscores
  gsea_res_path$pathway <- gsub("_", " ", gsea_res_path$pathway)
  
  return(gsea_res_path)
}

# --------- PLOT
# Plot pathway terms by FDR and fold enrichment
dotplot_gsea_path <- function(top_gsea_path_res, set, name_width, max_dot,
                              test_name = ("Treatment response"),
                              y_text = TRUE){
  # Whether to plot terms
  y_theme <- if (y_text) {
    element_text(size = 10)
  } else {
    element_blank()
  }
  # Dot plot - NES, FDR and set size
  p <- ggplot(top_gsea_path_res,
              aes(x = NES, y = reorder(pathway, NES))) +
    geom_point(aes(size = size, colour = log10FDR)) +
    # Vertical line at 0
    geom_vline(xintercept = 0, colour = 1, lwd = .5) +
    # Colour scale
    scale_colour_gradientn(colours = c("#c8e7f7", "#1b5482")) +
    # Point size range
    scale_size(range = c(2, max_dot)) +
    # Format
    labs(x = "NES", y = "Pathway",
         colour = expression("-log"[10]*"FDR"), size = "Gene Set Size") +
    # Control padding on x-axis, and fix the ticks plotted
    scale_x_continuous(
      breaks = seq(-3, 3, by = 1),
      expand = expansion(mult = c(.15, .1))) +
    # Control length of GO term on y-axis 
    scale_y_discrete(labels = function(x) str_wrap(x, width = name_width)) +
    # Theme
    theme_minimal() + 
    theme(panel.grid.minor = element_blank(),
          # Axis title fonts
          axis.title.x = element_text(size = 12),
          axis.title.y = y_theme,
          # Axis tick label fonts
          axis.text.x = element_text(size = 10),
          axis.text.y = element_text(size = 8),
          # Legend title fonts
          legend.title = element_text(size = 8),
          # Legend text fonts
          legend.text = element_text(size = 8),
          ) +
    ggtitle(paste(set, test_name))
  return(p)
}


#-------- EXPORT extended GSEA results in .csv
# EXPORT extended GSEA MSigDB results   
path_res_export <- function(path_res, db = org.Mm.eg.db){
  
  # Convert array of leadingEdge genes' Ensembl ID to a a single string
  path_res$leadingEdge <- lapply(path_res$leadingEdge, function(ids) {
    mapIds(db, keys = ids, column = "SYMBOL", keytype = "ENSEMBL",
           multiVals = "first") %>%  
      base::unname() %>% 
      paste(., collapse = ", ")
  })
  # Unlist leading edge genes
  path_res$leadingEdge <- unlist(path_res$leadingEdge)
  
  # Sort by NES
  path_res <- path_res %>% arrange(desc(NES))
  
  return(path_res)
} 
