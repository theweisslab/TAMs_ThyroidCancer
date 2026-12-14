
# marker genes of the 11 myeloid populations and scores of published macrophage signatures
# environment: Seurat 4.3 (marker defaults and log2 fold changes differ in Seurat 5)
# output: tables/myeloid_markers.csv, matusiak_scores.csv, ma_scores.csv

source('code/00_setup.R')

# ---- 1. each population against all other myeloid cells ----
myeloid_all <- readRDS(object_file('myeloid_with_giant_cells.rds'))
markers <- FindAllMarkers(myeloid_all, assay = 'RNA', only.pos = TRUE, test.use = 'wilcox',
                          min.pct = 0.1, logfc.threshold = 0.25)
write.csv(markers[markers$p_val_adj < 0.05, ], table_file('myeloid_markers.csv'), row.names = FALSE)
rm(myeloid_all)

# mean module score of each gene set in each population, and its z-score across populations
score_populations <- function(so, gene_sets) {
    gene_sets <- lapply(gene_sets, intersect, rownames(so))
    so <- AddModuleScore(so, features = unname(gene_sets), assay = 'RNA', name = 'set_score_')
    score <- as.matrix(so@meta.data[, paste0('set_score_', seq_along(gene_sets)), drop = FALSE])
    colnames(score) <- names(gene_sets)
    mean_score <- apply(score, 2, tapply, so$cluster_merged, mean)
    data.frame(expand.grid(population = rownames(mean_score), gene_set = colnames(mean_score)),
               mean_score = as.vector(mean_score), z_score = as.vector(scale(mean_score)),
               pct_above_0 = as.vector(apply(score > 0, 2, tapply, so$cluster_merged, mean)) * 100)
}

# ---- 2. Matusiak et al. 2024: the top 50 genes of each population, all myeloid cells ----
myeloid <- load_myeloid()
published <- read.csv(input$matusiak_markers)
published <- published[published$p_val_adj < 0.05 & published$gene %in% rownames(myeloid), ]
published <- published[order(-published$avg_log2FC), ]
matusiak_sets <- lapply(split(published$gene, published$cluster), head, 50)
write.csv(score_populations(myeloid, matusiak_sets), table_file('matusiak_scores.csv'), row.names = FALSE)
rm(myeloid)

# ---- 3. Ma et al. 2022: consensus and resident-tissue-like signatures, four macrophage populations ----
macrophages <- load_macrophages()
ma_sets <- read_gene_sets(input$ma_signatures)
ma_scores <- bind_rows(lapply(names(ma_sets), function(set) score_populations(macrophages, ma_sets[set])))
write.csv(ma_scores, table_file('ma_scores.csv'), row.names = FALSE)
