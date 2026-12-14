
# subset the myeloid cells of the atlas, re-integrate them with fastMNN and cluster them
# environment: Seurat 5 with SeuratWrappers and batchelor
# output: objects/myeloid_clustered.rds, column cluster_final

source('code/00_setup.R')
library(SeuratWrappers)
library(cluster)

integrate_and_cluster <- function(so, resolution) {
    so <- NormalizeData(so)
    so <- FindVariableFeatures(so, nfeatures = 3000)
    so <- RunFastMNN(object.list = SplitObject(so, split.by = 'Identifier'), features = 3000)
    so <- FindNeighbors(so, reduction = 'mnn', dims = 1:30)
    so <- FindClusters(so, resolution = resolution)
    RunUMAP(so, reduction = 'mnn', dims = 1:30)
}

# ---- 1. first round: find the clusters to remove ----
atlas <- readRDS(input$atlas)
myeloid_cells <- readRDS(input$myeloid_cells)
myeloid <- subset(atlas, cells = intersect(colnames(atlas), myeloid_cells))    # 54,532 cells
rm(atlas)
myeloid <- integrate_and_cluster(myeloid, resolution = 0.8)

# clusters 14 and 18 are granulocytes (neutrophils and mast cells): 1,166 cells.
# cluster numbers depend on the software versions, check the markers before reusing them
granulocyte_clusters <- c('14', '18')
myeloid <- subset(myeloid, cells = colnames(myeloid)[!myeloid$RNA_snn_res.0.8 %in% granulocyte_clusters])

# ---- 2. second round: final clustering, 53,366 cells, 15 clusters ----
myeloid <- integrate_and_cluster(myeloid, resolution = 0.5)

# every histology other than ATC and paratumor is a papillary carcinoma or one of its variants
histology <- as.character(myeloid$Histology)
stopifnot(all(c('ATC', 'PTC', 'Paratumor/Normal') %in% histology))
myeloid$Histology_Simplified <- ifelse(histology %in% c('ATC', 'Paratumor/Normal'), histology, 'PTC')

# clusters 1 and 13 carry the same FCN1+CD14+ monocyte markers
cluster <- as.character(myeloid$RNA_snn_res.0.5)
cluster[cluster == '13'] <- '1'

# ---- 3. reassign cells that lie closer to another cluster ----
# dist() on 53,366 cells needs about 11 GB
silhouette_width <- as.data.frame(silhouette(as.integer(cluster),
                                             dist(Embeddings(myeloid, 'mnn')[, 1:30]))[, 1:3])
closest <- as.character(ifelse(silhouette_width$sil_width > 0, silhouette_width$cluster, silhouette_width$neighbor))

# groups (cluster, closest cluster) of at least 50 cells were reviewed on marker expression and
# UMAP; these 13 groups, 3,812 cells, were reassigned
reassignment <- read.table(header = TRUE, colClasses = 'character', text = '
    from closest to
    1    6       6
    1    10      10
    2    4       4
    5    0       0
    5    2       3
    5    3       3
    5    7       0
    5    14      0
    7    1       1
    8    14      4
    8    4       4
    9    6       6
    9    9       6
')
hit <- match(paste(cluster, closest), paste(reassignment$from, reassignment$closest))
cat('reassigned cells:', sum(!is.na(hit)), '\n')
cluster_final <- ifelse(is.na(hit), cluster, reassignment$to[hit])
names(cluster_final) <- colnames(myeloid)
myeloid$cluster_final <- cluster_final

# ---- 4. remove the low quality clusters 7 and 9: 4,414 cells ----
myeloid <- subset(myeloid, cells = names(cluster_final)[!cluster_final %in% c('7', '9')])    # 48,952 cells
myeloid <- RunUMAP(myeloid, reduction = 'mnn', dims = 1:30)

# the reconstructed expression matrix is large and not used
if ('mnn.reconstructed' %in% Assays(myeloid)) {
    DefaultAssay(myeloid) <- 'RNA'
    myeloid[['mnn.reconstructed']] <- NULL
}
print(table(myeloid$cluster_final))
saveRDS(myeloid, object_file('myeloid_clustered.rds'))
