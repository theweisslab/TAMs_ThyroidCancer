
# ATC vs PTC differential expression on pseudobulk profiles (cell type x sample), edgeR
# output: tables/atc_vs_ptc.<population>.csv   all genes, each macrophage population
#         tables/cytokine_mean_expression.csv  mean expression per cell type, PTC and ATC samples
#         tables/cytokine_atc_vs_ptc.csv       selected cytokine genes, each cell type
# positive log2 fold change = higher in ATC

source('code/00_setup.R')
library(edgeR)

# raw counts of the cells of each sample x cell type, summed
make_pseudobulk <- function(counts, meta, min_cells = 20) {
    unit <- factor(paste(meta$sample, meta$cell_type, sep = '|'))
    sums <- counts %*% Matrix::sparse.model.matrix(~ 0 + unit)
    colnames(sums) <- levels(unit)
    units <- meta[match(levels(unit), unit), c('sample', 'cell_type', 'histology', 'study')]
    units$histology <- factor(units$histology, levels = c('PTC', 'ATC'))
    keep <- as.vector(table(unit)) >= min_cells
    list(counts = as.matrix(sums[, keep]), units = units[keep, ])
}

# study in the design: the effect is estimated within the studies that hold both histologies.
# NULL when a cell type has fewer than 3 samples of a histology or no such study
test_atc_vs_ptc <- function(pseudobulk, cell_type) {
    in_type <- pseudobulk$units$cell_type == cell_type
    units   <- pseudobulk$units[in_type, ]
    if (min(table(units$histology)) < 3) return(NULL)
    if (max(rowSums(table(units$study, units$histology) > 0)) < 2) return(NULL)
    design <- model.matrix(~ study + histology, data = units)
    y <- DGEList(pseudobulk$counts[, in_type])
    y <- y[filterByExpr(y, group = units$histology), , keep.lib.sizes = FALSE]
    y <- estimateDisp(calcNormFactors(y), design)
    test <- glmQLFTest(glmQLFit(y, design, robust = TRUE), coef = 'histologyATC')
    result <- topTags(test, n = Inf)$table
    data.frame(cell_type = cell_type, gene = rownames(result), result, row.names = NULL)
}

sample_meta <- function(so, cell_type) data.frame(
    sample    = as.character(so$orig.ident),
    cell_type = cell_type,
    histology = as.character(simplify_histology(so$Histology_Simplified)),
    study     = study_of(so$Paper))

# ---- 1. macrophage populations, all genes ----
macrophages <- load_macrophages()
meta <- sample_meta(macrophages, as.character(macrophages$cluster_merged))
keep <- which(meta$histology %in% c('PTC', 'ATC'))
pseudobulk <- make_pseudobulk(GetAssayData(macrophages, assay = 'RNA', slot = 'counts')[, keep], meta[keep, ])
for (population in macrophage_levels) {
    write.csv(test_atc_vs_ptc(pseudobulk, population),
              table_file(paste0('atc_vs_ptc.', short_name(population), '.csv')), row.names = FALSE)
}
rm(macrophages)

# ---- 2. cytokine genes in the cell types that may recruit or polarize macrophages ----
# the tumor cells of a sample are the malignant cells of the same histology
cell_types      <- c('myCAF', 'iCAF', 'Tumor', 'CD8_T', 'Treg', 'Endothelial', 'B_Cell')
cytokines       <- c('CSF1', 'CXCL12', 'CXCL3', 'CXCL8', 'CXCL16', 'CCL2', 'CCL5', 'CCL7')
tested_cytokines <- c('CSF1', 'CXCL12', 'CCL2', 'CCL5')

atlas <- load_atlas()
meta  <- sample_meta(atlas, safe_key(atlas$cell_type_tsplit))
meta$cell_type <- ifelse(meta$cell_type == meta$histology, 'Tumor', meta$cell_type)
keep <- which(meta$histology %in% c('PTC', 'ATC') & meta$cell_type %in% cell_types)
meta <- meta[keep, ]

expression <- as.matrix(GetAssayData(atlas, assay = 'RNA', slot = 'data')[cytokines, keep])
mean_expression <- aggregate(as.data.frame(t(expression)), meta[, c('histology', 'cell_type')], mean)
write.csv(mean_expression, table_file('cytokine_mean_expression.csv'), row.names = FALSE)

# the dispersion is estimated on all genes; p values are then corrected over the selected
# genes x cell types
pseudobulk <- make_pseudobulk(GetAssayData(atlas, assay = 'RNA', slot = 'counts')[, keep], meta)
result <- bind_rows(lapply(cell_types, function(cell_type) test_atc_vs_ptc(pseudobulk, cell_type)))
result <- result[result$gene %in% tested_cytokines, ]
result$FDR <- p.adjust(result$PValue, 'BH')
write.csv(result, table_file('cytokine_atc_vs_ptc.csv'), row.names = FALSE)
