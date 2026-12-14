
# composition across histologies with sccomp, study as random effect
# output: tables/sccomp.<scope>.csv, proportions.<scope>.csv
#   scope all_cells    the denominator is every cell of the sample
#   scope macrophages  the denominator is the four macrophage populations

source('code/00_setup.R')
library(sccomp)

run_composition <- function(meta, scope) {
    meta <- data.frame(sample     = as.character(meta$orig.ident),
                       histology  = simplify_histology(meta$Histology_Simplified),
                       study      = study_of(meta$Paper),
                       cell_group = meta$cell_group)
    meta <- meta[complete.cases(meta), ]

    set.seed(1)
    fit <- sccomp_estimate(meta, formula_composition = ~ histology + (1 | study),
                           sample = 'sample', cell_group = 'cell_group',
                           bimodal_mean_variability_association = TRUE,
                           inference_method = 'hmc', cores = 4, verbose = FALSE)
    result <- bind_rows(
        mutate(sccomp_test(fit), comparison = parameter),
        mutate(sccomp_test(fit, contrasts = 'histologyATC - histologyPTC'), comparison = 'ATC - PTC')
    ) |>
        filter(cell_group %in% macrophage_levels, !grepl('Intercept', comparison)) |>
        select(cell_group, comparison, c_lower, c_effect, c_upper, c_pH0, c_FDR)
    write.csv(result, table_file(paste0('sccomp.', scope, '.csv')), row.names = FALSE)

    # samples without a cell of a population count as 0
    n <- table(sample = meta$sample, cell_group = meta$cell_group)
    proportion <- as.data.frame(prop.table(n, 1), responseName = 'proportion')
    proportion$histology <- meta$histology[match(proportion$sample, meta$sample)]
    write.csv(proportion[proportion$cell_group %in% macrophage_levels, ],
              table_file(paste0('proportions.', scope, '.csv')), row.names = FALSE)
}

# ---- 1. all cells: broad atlas labels, myeloid cells with their subcluster ----
meta <- load_atlas()@meta.data
is_subclustered <- meta$cluster_merged %in% cluster_levels
meta$cell_group <- ifelse(is_subclustered, meta$cluster_merged, as.character(meta$IA_Broad_Simplified))
meta$cell_group[!is_subclustered & meta$cell_group == 'Myeloid'] <- 'Myeloid_unassigned'
run_composition(meta, 'all_cells')

# ---- 2. macrophages only ----
meta <- load_macrophages()@meta.data
meta$cell_group <- as.character(meta$cluster_merged)
run_composition(meta, 'macrophages')
