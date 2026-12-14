
# ligand-receptor interactions with CellChat, separately on the cells of PTC and of ATC samples
# output: objects/cellchat.<histology>.rds
#         tables/cellchat_interactions.csv  probability and permutation p value of every pair
#         tables/cellchat_pathways.csv      pathway level probabilities

source('code/00_setup.R')
library(CellChat)
options(future.globals.maxSize = 8 * 1024^3)

# '2: FOLR2+ mphage' -> 'M2_FOLR2'
cellchat_group <- function(label) {
    ifelse(label %in% all_levels, paste(safe_key(label), short_name(label), sep = '_'), safe_key(label))
}

atlas <- load_atlas()
histology <- simplify_histology(atlas$Histology_Simplified)
group <- setNames(cellchat_group(atlas$cell_type_tsplit), colnames(atlas))
expression <- GetAssayData(atlas, assay = 'RNA', slot = 'data')
rm(atlas)

run_cellchat <- function(cells) {
    meta <- data.frame(labels = factor(group[cells]), row.names = cells)
    cellchat <- createCellChat(object = expression[, cells], meta = meta, group.by = 'labels')
    cellchat@DB <- CellChatDB.human    # the complete database, with non-protein signaling
    cellchat <- subsetData(cellchat)
    cellchat <- identifyOverExpressedGenes(cellchat)
    cellchat <- identifyOverExpressedInteractions(cellchat)
    cellchat <- computeCommunProb(cellchat, type = 'triMean', population.size = FALSE, nboot = 100)
    cellchat <- filterCommunication(cellchat, min.cells = 10)
    cellchat <- computeCommunProbPathway(cellchat)
    cellchat <- aggregateNet(cellchat)
    netAnalysis_computeCentrality(cellchat, slot.name = 'netP')
}

# the groups shown in the figures
focus <- c(cellchat_group(macrophage_levels), 'myCAF', 'iCAF', 'ATC', 'PTC', 'CD4_T', 'CD8_T', 'Treg', 'B_Cell', 'Endothelial')
interactions <- pathways <- list()
for (h in c('PTC', 'ATC')) {
    cellchat <- run_cellchat(names(group)[which(histology == h)])
    saveRDS(cellchat, object_file(paste0('cellchat.', h, '.rds')))
    groups <- intersect(focus, levels(cellchat@idents))
    interactions[[h]] <- subsetCommunication(cellchat, sources.use = groups, targets.use = groups, thresh = 1)
    pathways[[h]]     <- subsetCommunication(cellchat, sources.use = groups, targets.use = groups, slot.name = 'netP')
}
write.csv(bind_rows(interactions, .id = 'histology'), table_file('cellchat_interactions.csv'), row.names = FALSE)
write.csv(bind_rows(pathways, .id = 'histology'), table_file('cellchat_pathways.csv'), row.names = FALSE)
