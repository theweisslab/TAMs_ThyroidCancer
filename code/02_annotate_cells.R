
# name the myeloid populations, annotate the T cells and transfer both to the atlas
# output: objects/myeloid_with_giant_cells.rds, myeloid.rds, atlas_annotated.rds
#   cluster_merged    myeloid subclusters, atlas labels for every other cell
#   cell_type_tsplit  the same, with the T cells split into CD4 T, CD8 T and Treg (atlas only)

source('code/00_setup.R')

# ---- 1. myeloid populations ----
myeloid <- readRDS(object_file('myeloid_clustered.rds'))
label <- unname(cluster_names[as.character(myeloid$cluster_final)])
stopifnot(!anyNA(label))
myeloid$cluster_merged <- factor(label, levels = all_levels)
Idents(myeloid) <- 'cluster_merged'
saveRDS(myeloid, object_file('myeloid_with_giant_cells.rds'))

# the giant cells (113 cells) come from one patient: excluded from everything downstream
giant_cells <- colnames(myeloid)[myeloid$cluster_merged == giant_cell_level]
myeloid <- subset(myeloid, cells = setdiff(colnames(myeloid), giant_cells))
myeloid$cluster_merged <- factor(as.character(myeloid$cluster_merged), levels = cluster_levels)
Idents(myeloid) <- 'cluster_merged'
print(table(myeloid$cluster_merged))
saveRDS(myeloid, object_file('myeloid.rds'))

# ---- 2. T cells, per cluster at resolution 0.4 ----
# a cluster with CD3 detected in fewer than 50% of its cells is NK; the others are CD8 T or CD4 T
# when the detection of one lineage exceeds the other by more than 5 points
t_cells <- readRDS(input$t_cells)
t_cluster  <- droplevels(factor(as.character(t_cells$RNA_snn_res.0.4)))
t_data     <- GetAssayData(t_cells, assay = 'RNA', slot = 'data')
pct_detected <- function(genes) {
    tapply(Matrix::colSums(t_data[intersect(genes, rownames(t_data)), , drop = FALSE] > 0) > 0, t_cluster, mean)
}
cd3 <- pct_detected(c('CD3D', 'CD3E', 'CD3G'))
cd8 <- pct_detected(c('CD8A', 'CD8B'))
cd4 <- pct_detected(c('CD4', 'CD40LG'))
t_call <- ifelse(cd3 < 0.5, 'NK', ifelse(cd8 - cd4 > 0.05, 'CD8_T', ifelse(cd4 - cd8 > 0.05, 'CD4_T', 'T_other')))
t_call[c('4', '13')] <- 'Treg'    # the FOXP3+ clusters
t_label <- setNames(t_call[as.character(t_cluster)], colnames(t_cells))
print(table(t_label))

# ---- 3. atlas ----
atlas <- readRDS(input$atlas)
atlas <- subset(atlas, cells = setdiff(colnames(atlas), giant_cells))
atlas_label <- setNames(as.character(atlas$Broad_Labels_CAFs_pEMT_Included), colnames(atlas))
stopifnot(colnames(myeloid) %in% names(atlas_label), names(t_label) %in% names(atlas_label))
atlas_label[colnames(myeloid)] <- as.character(myeloid$cluster_merged)
atlas$cluster_merged <- atlas_label
atlas_label[names(t_label)] <- t_label
atlas$cell_type_tsplit <- atlas_label
print(table(atlas$cell_type_tsplit))
saveRDS(atlas, object_file('atlas_annotated.rds'))
