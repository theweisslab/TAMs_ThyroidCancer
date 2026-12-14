
# signature genes of each myeloid population, and the gene ranking used for GSEA
# environment: Seurat 5 with presto (the same Wilcoxon test, much faster on the full atlas)
# output: objects/myeloid_signatures.rds, tables/myeloid_signatures.csv,
#         tables/macrophage_de.<population>.csv

source('code/00_setup.R')

# ---- 1. signatures ----
# genes higher than in the other myeloid cells and than in all non-myeloid cells, detected in more
# than 50% of the population and fewer than 10% of the non-myeloid cells, top 30 by log2 fold
# change against the other myeloid cells
atlas <- load_atlas()
atlas <- subset(atlas, cells = colnames(atlas)[atlas$cluster_merged != 'Myeloid'])
Idents(atlas) <- 'cluster_merged'
non_myeloid <- setdiff(unique(atlas$cluster_merged), cluster_levels)

signatures <- lapply(setNames(cluster_levels, cluster_levels), function(population) {
    within  <- FindMarkers(atlas, ident.1 = population, ident.2 = setdiff(cluster_levels, population), only.pos = TRUE)
    outside <- FindMarkers(atlas, ident.1 = population, ident.2 = non_myeloid, only.pos = TRUE)
    genes <- intersect(rownames(within), rownames(outside))
    genes <- genes[within[genes, 'pct.1'] > 0.5 & outside[genes, 'pct.2'] < 0.1]
    head(genes[order(-within[genes, 'avg_log2FC'])], 30)
})
saveRDS(signatures, object_file('myeloid_signatures.rds'))
write.csv(stack(signatures), table_file('myeloid_signatures.csv'), row.names = FALSE)
rm(atlas)

# ---- 2. each macrophage population against the other three ----
# the ranking combines the direction of the change with its significance
macrophages <- load_macrophages()
for (population in macrophage_levels) {
    de <- FindMarkers(macrophages, ident.1 = population, ident.2 = setdiff(macrophage_levels, population),
                      test.use = 'wilcox', logfc.threshold = 0, min.pct = 0.01)
    de$gene <- rownames(de)
    de$rank <- sign(de$avg_log2FC) * -log10(de$p_val + 1e-300)
    write.csv(de, table_file(paste0('macrophage_de.', short_name(population), '.csv')), row.names = FALSE)
}
