
# differential abundance of cell neighbourhoods within the myeloid compartment with miloR
# output: tables/milo.<contrast>.csv

source('code/00_setup.R')
library(miloR)
library(SingleCellExperiment)

myeloid <- load_myeloid()
myeloid$histology <- simplify_histology(myeloid$Histology_Simplified)
myeloid$study     <- study_of(myeloid$Paper)
myeloid$sample    <- as.character(myeloid$orig.ident)

# samples with fewer than 20 myeloid cells are left out
n_cells <- table(myeloid$sample)
keep <- !is.na(myeloid$histology) & myeloid$sample %in% names(n_cells)[n_cells >= 20]
myeloid <- subset(myeloid, cells = colnames(myeloid)[keep])
design <- distinct(myeloid@meta.data[, c('sample', 'histology', 'study')])
stopifnot(!anyDuplicated(design$sample))
rownames(design) <- design$sample

milo <- Milo(as.SingleCellExperiment(myeloid))
reduction <- grep('^mnn$', reducedDimNames(milo), ignore.case = TRUE, value = TRUE)
set.seed(1)
milo <- buildGraph(milo, k = 30, d = 30, reduced.dim = reduction)
milo <- makeNhoods(milo, prop = 0.1, k = 30, d = 30, refined = TRUE, reduced_dims = reduction)
milo <- countCells(milo, meta.data = as.data.frame(colData(milo)), sample = 'sample')

contrasts <- c(ATC_vs_PTC = 'histologyATC - histologyPTC', ATC_vs_Para = 'histologyATC', PTC_vs_Para = 'histologyPTC')
for (contrast in names(contrasts)) {
    result <- testNhoods(milo, design = ~ study + histology, design.df = design,
                         model.contrasts = contrasts[[contrast]], norm.method = 'logMS',
                         fdr.weighting = 'graph-overlap', reduced.dim = reduction)
    result <- annotateNhoods(milo, result, coldata_col = 'cluster_merged')
    result$cluster_merged[result$cluster_merged_fraction < 0.7] <- 'Mixed'
    cat(contrast, ':', sum(result$SpatialFDR < 0.1, na.rm = TRUE), 'of', nrow(result),
        'neighbourhoods at spatial FDR < 0.1\n')
    write.csv(result, table_file(paste0('milo.', contrast, '.csv')), row.names = FALSE)
}
