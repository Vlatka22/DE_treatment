
# --------- Count distribution 
# Gene expression in a tidy format (and log10counts)
get_long <- function(data, metadata){
  # Add a gene name column, gather expressions as 'count' variable
  data_long <-  as.data.frame(data) %>% mutate(gene = row.names(data)) %>% 
    pivot_longer(
      cols = -gene, # all but gene names column
      names_to = "sample",
      values_to = "count"
    )  
  
  # Add sample meta data
  data_long <- metadata %>% mutate(sample = row.names(metadata)) %>%
    left_join(data_long, metadata, by = "sample")
  
  # Add log10 counts
  data_long$log_count <- log10(data_long$count + 1) # equals zeros to count 1 (min log10x=0)
  
  return(data_long)
}

# Plot count distribution of all samples, coloured by "property" 
# and (optional) organised by "facet_by"
plot_counts <- function(data, metadata, property, col_code, facet_by = NULL, 
                        if_leg = T){
  
  # Convert data to a tidy format (and add log10counts)
  data_long = get_long(data, metadata)
  
  # Legend
  leg_pos <- ifelse(if_leg, "right", "none")
  
  # Plot
  p <- ggplot(data_long, aes(x = sample, y = log_count, 
                             fill = {{property}})) +
    geom_boxplot(outlier.size = .6) +
    # Colour code
    scale_fill_manual(values = col_code) +
    # Formatting
    theme_classic() + 
    theme(axis.text.x = element_text(angle = 45, hjust = 1),
          legend.position = leg_pos) +
    labs(x = "Sample", y = expression("log"[10]*"count")) +
    ggtitle("All samples")  
  
  if (!is.null(facet_by))
    p <- p +
    # Facet
    facet_wrap(as.formula(paste("~", facet_by)), scales = "free") + 
    # Formatting
    ggtitle(paste("By", facet_by))
  
  return(p)
}

# -------- Differential expression analysis
# = Extract DESeq results from DESeqDataSet object - helper
get_de_treatment <- function(dds){
  
  # Get DESeqResults object (res) from DESeqDataSet (dds)
  res <- results(dds, contrast = c("condition", "T", "C"))
  
  # Extract results as dataframe
  res <- as.data.frame(res) %>%  rownames_to_column("gene_id")
  
  # Output stats
  print( paste0("# padj < 0.05: ", sum(res$padj < 0.05, na.rm = T)) )
  print( paste0("# pvalue < 0.05: ", sum(res$pvalue < 0.05, na.rm = T)) )
  return(res)
}

# = DEA (set design, run de analysis, export results)
get_res <- function(dds, genotype){
  
  # Subset per genotype
  dds <- dds[, dds$genotype == genotype]
  
  # Set experiment design and run DESeq analysis
  design(dds) <- ~ line_replicate + condition
  dds <- DESeq(dds)
  
  # Extract the 'condition T vs. C' result
  res <- get_de_treatment(dds)
  return(res)
}

# --------- Extend results
# Extend DE results (log10p, -log10FDR and gene name)
add_res <- function(res, gene_info){
  res$log10p <- -log10(res$pvalue)
  res$log10FDR <- -log10(res$padj)
  # Add gene names 
  res <- left_join(res, gene_info, by = "gene_id")
  return(res)
}

# --------- Plot expression of top n most significant genes
# - Get tidy top genes expression data
get_long_top <- function(counts, top_res, metadata){
  
  # Get counts for top genes, transform and add metadata as factors
  data <- data.frame(t(counts[top_res$gene_id,])) %>%
    setNames(top_res$gene_name) %>%
    mutate(
      Sample    = rownames(.),
      Genotype  = factor(metadata$genotype),
      Condition = factor(metadata$condition),
      Cell_Line = factor(metadata$cell_line),
      Replicate = factor(metadata$replicate)
    ) 
  # Convert to tidy, long format
  data_long <- data %>% 
    # Keep sample names for control
    mutate(Sample = row.names(data)) %>% 
    pivot_longer(
      cols = -c(Sample,  Genotype, Condition, Cell_Line, Replicate),
      names_to = "Gene", 
      values_to = "Expression"
    )
  return(data_long)
}

# - Plot expression of top n most significant genes in a sample vs control
# Link paired samples (replicate-wise)
plot_top_DE_repl <- function(counts, cond_compared, control_name,
                             cell_line, cond_filtered, filter_name,
                             top_res, metadata, set, col_code){
  
  # Get top genes counts in tidy format
  top_data <- get_long_top(counts, top_res, metadata)

  # Plot
  p <- top_data %>%
    
    # Select conditions to compare
    dplyr::filter( .data[[cond_compared]] %in% c(control_name, set) ) %>%
    # Select cell line
    dplyr::filter(Cell_Line %in% c(cell_line)) %>%
    # Select other condition
    dplyr::filter( .data[[cond_filtered]] == filter_name) %>%

    # Plot
    ggplot(aes(x = .data[[cond_compared]], y = Expression,
               group = Replicate)) +
    geom_point(size = 2.5) +
    geom_point(size = 2, aes(colour = .data[[cond_compared]])) +
    
    # Link replicates (set in aes(group))
    geom_line(colour = "darkgray", linewidth = .5) +
    
    # Colour code
    scale_colour_manual(values = col_code) +
    # Facet by gene
    facet_wrap(~ Gene, scales = "free_y") +
    # Formatting
    theme_bw() +
    theme(panel.grid.minor = element_blank()) +
    ggtitle(paste(set, " vs.", control_name, " in:",
                   cond_filtered, filter_name, cell_line))
  return(p)
}
