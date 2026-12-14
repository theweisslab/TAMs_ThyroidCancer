
# bulk RNA-seq: cell type fractions with BayesPrism, the atlas as reference
# output: tables/bulk_fractions.<cohort>.csv

source('code/00_setup.R')
library(BayesPrism)

# ---- 1. reference: at most 5,000 cells per cell type ----
atlas <- load_atlas()
Idents(atlas) <- 'cluster_merged'
atlas <- subset(atlas, downsample = 5000)
cell_type <- as.character(atlas$cluster_merged)
reference <- t(as.matrix(GetAssayData(atlas, assay = 'RNA', slot = 'counts')))
rm(atlas)
reference <- cleanup.genes(input = reference, input.type = 'count.matrix', species = 'hs',
                           gene.group = c('Rb', 'Mrp', 'other_Rb', 'chrM', 'MALAT1'), exp.cells = 5)

# ---- 2. deconvolution ----
deconvolve <- function(bulk, cohort) {
    genes <- intersect(colnames(reference), rownames(bulk))
    prism <- new.prism(reference = reference[, genes], mixture = t(bulk[genes, ]), input.type = 'count.matrix',
                       cell.type.labels = cell_type, cell.state.labels = cell_type, key = NULL,
                       outlier.cut = 0.01, outlier.fraction = 0.1)
    result <- run.prism(prism, n.cores = 48)
    saveRDS(result, object_file(paste0('bayesprism.', cohort, '.rds')))
    fraction <- get.fraction(result, which.theta = 'final', state.or.type = 'type')
    write.csv(data.frame(sample = sample_name(rownames(fraction)), fraction, check.names = FALSE),
              table_file(paste0('bulk_fractions.', cohort, '.csv')), row.names = FALSE)
}

deconvolve(read_vumc_counts(), 'vumc')
deconvolve(read_bulk_counts(input$bulk_tcga, 'gene'), 'tcga')
