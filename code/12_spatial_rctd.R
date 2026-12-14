
# deconvolution of the Visium sections with RCTD (full mode), the atlas as reference
# output: objects/rctd.<reference>.rds, one list per section: weights (spots x cell types) and
#         xy (spot coordinates, 2 units = 100 um between neighbouring spots)
#   reference merged  NK/T cells with their atlas label
#   reference tsplit  T cells split into CD4 T, CD8 T and Treg

source('code/00_setup.R')
library(spacexr)

sections <- read.csv(input$visium_sections)$section
atlas <- load_atlas()

# cell types with at least 25 cells, at most 5,000 cells each
make_reference <- function(label) {
    cell_type <- setNames(safe_key(label), colnames(atlas))
    n <- table(cell_type)
    cell_type <- cell_type[cell_type %in% names(n)[n >= 25]]
    set.seed(42)
    cells <- unlist(lapply(split(names(cell_type), cell_type), function(x) {
        if (length(x) > 5000) sample(x, 5000) else x
    }), use.names = FALSE)
    counts <- GetAssayData(atlas, assay = 'RNA', slot = 'counts')[, cells]
    Reference(counts, factor(cell_type[cells]), Matrix::colSums(counts))
}

run_rctd <- function(section, reference) {
    visium <- readRDS(sprintf(input$visium_object, section))
    coord  <- visium@images[[1]]@coordinates
    query  <- SpatialRNA(data.frame(x = coord$imagecol, y = -coord$imagerow, row.names = rownames(coord)),
                         GetAssayData(visium, assay = 'Spatial', slot = 'counts'), visium$nCount_Spatial)
    rctd <- run.RCTD(create.RCTD(query, reference, max_cores = 4), doublet_mode = 'full')

    # spots that RCTD could not fit get a weight of 0
    fitted  <- as.matrix(normalize_weights(rctd@results$weights))
    weights <- matrix(0, nrow(coord), ncol(fitted), dimnames = list(rownames(coord), colnames(fitted)))
    weights[rownames(fitted), ] <- fitted
    weights[is.na(weights)] <- 0
    list(weights = weights, xy = cbind(coord$col, coord$row * sqrt(3)))
}

merged <- make_reference(atlas$cluster_merged)
saveRDS(lapply(setNames(sections, sections), run_rctd, reference = merged), object_file('rctd.merged.rds'))

# T cell clusters that are neither CD4 T, CD8 T nor Treg are left out of the second reference
label <- atlas$cell_type_tsplit
atlas <- subset(atlas, cells = colnames(atlas)[safe_key(label) %in% c(levels(merged@cell_types), 'CD4_T', 'CD8_T', 'Treg')])
tsplit <- make_reference(atlas$cell_type_tsplit)
saveRDS(lapply(setNames(sections, sections), run_rctd, reference = tsplit), object_file('rctd.tsplit.rds'))
