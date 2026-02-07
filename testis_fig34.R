library(edgeR)
library(tidyverse)

run_pairwise_edger <- function(count_matrix, group_info, 
                               group_col = "Group", 
                               sample_col = "Sample",
                               min_cpm = 1, 
                               min_samples = 2,
                               padj_cutoff = 0.05,
                               lfc_cutoff = 0.5) {
  
  groups <- unique(group_info[[group_col]])
  n_groups <- length(groups)
  pairs <- combn(groups, 2, simplify = FALSE)
  
  all_results <- list()
  summary_table <- data.frame()
  
  for (i in seq_along(pairs)) {
    pair <- pairs[[i]]
    group1 <- pair[1]
    group2 <- pair[2]
    comparison_name <- paste0(group1, "_vs_", group2)
    samples_to_use <- group_info[[sample_col]][group_info[[group_col]] %in% c(group1, group2)]
    counts_subset <- count_matrix[, samples_to_use, drop = FALSE]
    group_subset <- factor(group_info[[group_col]][group_info[[sample_col]] %in% samples_to_use])
    group_subset <- relevel(group_subset, ref = group1)  
    dge <- DGEList(counts = counts_subset, group = group_subset)
    keep <- rowSums(cpm(dge) > min_cpm) >= min_samples
    dge <- dge[keep, , keep.lib.sizes = FALSE]
    dge <- calcNormFactors(dge)
    dge <- estimateCommonDisp(dge)
    dge <- estimateTagwiseDisp(dge)
    et <- exactTest(dge, pair = c(group1, group2))
    results <- topTags(et, n = Inf, sort.by = "none")$table
    results$Gene <- rownames(results)
    colnames(results)[colnames(results) == "logFC"] <- "log2FoldChange"
    results$Comparison <- comparison_name
    results$BaseGroup <- group1
    results$TestGroup <- group2
    
    results$Significance <- "NS"
    results$Significance[results$log2FoldChange > lfc_cutoff & results$FDR < padj_cutoff] <- "Up"
    results$Significance[results$log2FoldChange < -lfc_cutoff & results$FDR < padj_cutoff] <- "Down"
    results$Significance <- factor(results$Significance, levels = c("Down", "NS", "Up"))
    all_results[[comparison_name]] <- results
    
    summary_stats <- data.frame(
      Comparison = comparison_name,
      Total_Genes = nrow(results),
      Up_regulated = sum(results$Significance == "Up"),
      Down_regulated = sum(results$Significance == "Down"),
      NS = sum(results$Significance == "NS"),
      stringsAsFactors = FALSE
    )
    summary_table <- rbind(summary_table, summary_stats)
  }
  
  combined_results <- do.call(rbind, all_results)
  rownames(combined_results) <- NULL
  
  return(list(
    detailed_results = all_results,
    combined_results = combined_results,
    summary = summary_table,
    group_pairs = pairs
  ))
}


mouse_leydig_count=read.table('mouse_leydig.featurecounts.full.tsv')
colnames(mouse_leydig_count)=mouse_leydig_count[1,]
mouse_leydig_count=mouse_leydig_count[-1,]
rownames(mouse_leydig_count)=mouse_leydig_count[,1]
mouse_leydig_count=mouse_leydig_count[,-c(1:6)]


group_info <- data.frame(
  Sample = colnames(mouse_leydig_count),
  Group = rep(c("nc.igg", "nc.pbs", "si.fc1", "si.nc.igg", "si.nc.pbs",'si.fc4'), each = 3),
  stringsAsFactors = FALSE
)

all(colnames(mouse_leydig_count) == group_info$Sample)  # 应为 TRUE

results <- run_pairwise_edger(
  count_matrix = mouse_leydig_count,
  group_info = group_info,
  group_col = "Group",
  sample_col = "Sample",
  min_cpm = 1,         
  min_samples = 2,     
  padj_cutoff = 0.05, 
  lfc_cutoff = 0.5      
)


output_dir <- "mouse_edgeR_pairwise_results"
if (!dir.exists(output_dir)) dir.create(output_dir)

for (comp_name in c('nc.igg_vs_nc.pbs','si.nc.igg_vs_si.nc.pbs','si.fc1_vs_si.nc.igg','si.fc4_vs_si.nc.igg')) {
  filename <- file.path(output_dir, paste0('mouse_',comp_name, "_DEGs.csv"))
  write.csv(results$detailed_results[[comp_name]], file = filename, row.names = FALSE)
}

results1=subset(results$combined_results,Comparison %in% c('nc.igg_vs_nc.pbs','si.nc.igg_vs_si.nc.pbs','si.fc1_vs_si.nc.igg','si.fc4_vs_si.nc.igg'))
write.csv(results1, file = "mouse_leydig_comparisons_combined.csv", row.names = FALSE)

results2=subset(results1,Significance != 'NS')
write.csv(results2, file = "mouse_leydig_comparisons_combined_Significance.csv", row.names = FALSE)

