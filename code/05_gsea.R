
# gene set enrichment of the four macrophage populations, MSigDB C5 (ontology)
# output: tables/gsea_c5.csv, gsea_gobp_top5.csv

source('code/00_setup.R')
library(fgsea)

pathways <- gmtPathways(input$msigdb_c5)
set.seed(42)
gsea <- bind_rows(lapply(macrophage_levels, function(population) {
    de <- read.csv(table_file(paste0('macrophage_de.', short_name(population), '.csv')))
    ranking <- sort(setNames(de$rank, de$gene)[is.finite(de$rank)], decreasing = TRUE)
    result <- fgsea(pathways, ranking, minSize = 15, maxSize = 500, nPermSimple = 10000)
    result$leadingEdge <- vapply(result$leadingEdge, paste, '', collapse = ';')
    data.frame(population = population, result)
}))
write.csv(gsea, table_file('gsea_c5.csv'), row.names = FALSE)

top <- gsea |>
    filter(grepl('^GOBP_', pathway), padj < 0.05) |>
    group_by(population) |>
    slice_max(abs(NES), n = 5)
write.csv(top, table_file('gsea_gobp_top5.csv'), row.names = FALSE)
