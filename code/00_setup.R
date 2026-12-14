
# paths, labels and helpers shared by every script; run the scripts from the repository root

suppressPackageStartupMessages({
    library(Seurat)
    library(dplyr)
    library(ggplot2)
})

data_dir   <- Sys.getenv('DATA_DIR', 'data')
result_dir <- Sys.getenv('RESULT_DIR', 'results')
for (d in c('objects', 'tables')) {
    dir.create(file.path(result_dir, d), showWarnings = FALSE, recursive = TRUE)
}
object_file <- function(f) file.path(result_dir, 'objects', f)
table_file  <- function(f) file.path(result_dir, 'tables', f)

# the README describes the content of each input
input <- list(
    atlas             = file.path(data_dir, 'atlas.rds'),
    myeloid_cells     = file.path(data_dir, 'myeloid_cell_ids.rds'),
    t_cells           = file.path(data_dir, 't_cells.rds'),
    msigdb_c5         = file.path(data_dir, 'c5.all.v2024.1.Hs.symbols.gmt'),
    matusiak_markers  = file.path(data_dir, 'matusiak_2024_cluster_markers.csv'),
    ma_signatures     = 'gene_sets/ma_2022_macrophage_signatures.tsv',
    bulk_vumc         = file.path(data_dir, 'bulk_vumc_counts.tsv'),
    bulk_vumc_samples = file.path(data_dir, 'bulk_vumc_samples.csv'),
    bulk_tcga         = file.path(data_dir, 'bulk_tcga_thca_counts.tsv'),
    visium_sections   = file.path(data_dir, 'visium_sections.csv'),
    visium_object     = file.path(data_dir, 'visium', '%s.rds')
)

# ---- myeloid populations ----
# final name of each cluster of 01_myeloid_clustering.R; clusters 2 and 3 are one population
cluster_names <- c(
    '0'  = '0: cDC2',
    '1'  = '1: FCN1+CD14+ monocyte',
    '2'  = '2: FOLR2+ mphage',
    '3'  = '2: FOLR2+ mphage',
    '4'  = '3: SPP1+MARCO+ mphage',
    '5'  = '4: CXCL10+ mphage',
    '6'  = '5: IL1B+ mphage',
    '8'  = '6: Proliferating cell',
    '10' = '7: FCN1+CD16+ monocyte',
    '11' = '8: LAMP3+ cDC3',
    '12' = '9: CLEC9A+BATF3+ cDC1',
    '14' = '10: osteoclast-like giant cell'
)
all_levels        <- unique(unname(cluster_names))
giant_cell_level  <- '10: osteoclast-like giant cell'
cluster_levels    <- setdiff(all_levels, giant_cell_level)
macrophage_levels <- c('2: FOLR2+ mphage', '3: SPP1+MARCO+ mphage', '4: CXCL10+ mphage', '5: IL1B+ mphage')

# ---- histology and study ----
histology_levels <- c('Para', 'PTC', 'ATC')

simplify_histology <- function(x) {
    x <- as.character(x)
    x[x %in% c('Paratumor/Normal', 'Paratumor', 'Normal')] <- 'Para'
    factor(x, levels = histology_levels)
}

# the adjacent normal samples of Lee24 are stored as a separate entry of the same study
study_of <- function(paper) sub('^Lee24_Normal$', 'Lee24', as.character(paper))

# ---- names that are safe as column names ----
# '2: FOLR2+ mphage' -> 'FOLR2'
short_name <- function(label) gsub('[^A-Za-z0-9]+', '', sub('\\s*mphage$', '', sub('^[0-9]+:\\s*', '', label)))

# '2: FOLR2+ mphage' -> 'M2'; other labels lose their special characters
safe_key <- function(label) {
    other <- gsub('^_|_$', '', gsub('_+', '_', gsub('[^A-Za-z0-9_]', '', label)))
    other <- ifelse(grepl('^[0-9]', other), paste0('X', other), other)
    ifelse(label %in% all_levels, paste0('M', sub(':.*$', '', label)), other)
}

# ---- loaders ----
load_myeloid     <- function() readRDS(object_file('myeloid.rds'))
load_atlas       <- function() readRDS(object_file('atlas_annotated.rds'))
load_macrophages <- function() {
    so <- load_myeloid()
    so <- subset(so, cells = colnames(so)[so$cluster_merged %in% macrophage_levels])
    so$cluster_merged <- droplevels(so$cluster_merged)
    Idents(so) <- 'cluster_merged'
    so
}

# genes x samples raw counts; rows of the same gene symbol are summed. an X that R puts in front of
# a sample name starting with a digit is removed
read_bulk_counts <- function(file, gene_column, annotation_columns = character(0)) {
    d <- read.table(file, header = TRUE, check.names = FALSE)
    is_sample <- vapply(d, is.numeric, logical(1)) & !colnames(d) %in% c(gene_column, annotation_columns)
    counts <- rowsum(as.matrix(d[, is_sample]), d[[gene_column]])
    colnames(counts) <- sample_name(colnames(counts))
    counts
}
sample_name <- function(x) sub('^X(?=[0-9])', '', x, perl = TRUE)

read_vumc_counts <- function() {
    read_bulk_counts(input$bulk_vumc, 'Feature_gene_name', c('Feature_length', 'Feature_start', 'Feature_end'))
}

# tab-separated file: set name, then comma separated genes
read_gene_sets <- function(file) {
    d <- read.delim(file, header = FALSE, comment.char = '#', col.names = c('set', 'genes'))
    setNames(strsplit(d$genes, ','), d$set)
}
