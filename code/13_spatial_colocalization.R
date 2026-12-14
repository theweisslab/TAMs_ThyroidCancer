
# colocalization (SpaGene score) and distance between cell types on the RCTD weights
# output: tables/spagene.csv         -z per section and pair, positive = more contact than chance
#         tables/spagene_tests.csv   adult PTC vs ATC sections, Welch t-test
#         tables/distances.csv       mean distance to the nearest positive spot, um
#         tables/distance_tests.csv  paired t-tests across sections, log2(um + 1)

source('code/00_setup.R')

sections    <- read.csv(input$visium_sections)    # columns section, category
macrophages <- safe_key(macrophage_levels)

# ---- 1. SpaGene score ----
# as SpaGene_LR(), except that the spot itself counts as its own neighbour: two cell types in the
# same spot are in contact. neighbours: spots x 7 indices, the first column is the spot
contact_score <- function(set1, set2, neighbours) {
    hit     <- matrix(match(neighbours[set1, ], set2), nrow = length(set1))
    degree1 <- rowSums(!is.na(hit))
    degree2 <- tabulate(hit[!is.na(hit)], nbins = length(set2))
    bins    <- 2 * ncol(neighbours) + 1
    sum(cumsum(tabulate(c(degree1, degree2) + 1, nbins = bins) / length(set1)))
}

# the score of each pair of top 5% spot sets against 500 random pairs of sets of the same size;
# the two directions of a pair are averaged
spagene_section <- function(section, populations, partners) {
    weights <- section$weights
    n     <- nrow(weights)
    n_top <- floor(0.05 * n)
    neighbours <- RANN::nn2(section$xy, k = 7)$nn.idx
    set.seed(1)
    random  <- replicate(500, contact_score(sample(n, n_top), sample(n, n_top), neighbours))
    top_set <- function(type) order(weights[, type], sample(n), decreasing = TRUE)[seq_len(n_top)]
    pairs <- expand.grid(macrophage = populations, partner = partners, stringsAsFactors = FALSE)
    pairs$minus_z <- mapply(function(a, b) {
        score <- c(contact_score(top_set(a), top_set(b), neighbours), contact_score(top_set(b), top_set(a), neighbours))
        -mean((score - mean(random)) / sd(random))
    }, pairs$macrophage, pairs$partner)
    pairs
}

rctd <- lapply(readRDS(object_file('rctd.merged.rds')), function(x) {
    fitted <- rowSums(x$weights) > 0
    list(weights = cbind(x$weights[fitted, ], Tumor = rowSums(x$weights[fitted, c('PTC', 'ATC')])), xy = x$xy[fitted, ])
})
rctd_tsplit <- lapply(readRDS(object_file('rctd.tsplit.rds')), function(x) {
    x$weights <- cbind(x$weights, T = rowSums(x$weights[, c('CD4_T', 'CD8_T', 'Treg')]))
    x
})
spagene <- bind_rows(
    bind_rows(lapply(rctd, spagene_section, macrophages, c('Tumor', 'myCAF', 'iCAF')), .id = 'section'),
    bind_rows(lapply(rctd_tsplit, spagene_section, macrophages, c('T', 'CD4_T', 'CD8_T', 'Treg', 'B_Cell')), .id = 'section'))
spagene$category <- sections$category[match(spagene$section, sections$section)]
write.csv(spagene, table_file('spagene.csv'), row.names = FALSE)

spagene_tests <- spagene |>
    group_by(macrophage, partner) |>
    summarise(mean_ptc = mean(minus_z[category == 'Adult PTC']), mean_atc = mean(minus_z[category == 'ATC']),
              p = t.test(minus_z[category == 'Adult PTC'], minus_z[category == 'ATC'])$p.value, .groups = 'drop')
write.csv(spagene_tests, table_file('spagene_tests.csv'), row.names = FALSE)

# ---- 2. distances ----
# a spot is positive for a type when its weight is above 0.1. the distance of a type to an anchor
# is the mean over its positive spots of the distance to the nearest positive spot of the anchor
distance_to <- function(type, anchor) bind_rows(lapply(rctd, function(x) {
    from <- x$weights[, type] > 0.1
    to   <- x$weights[, anchor] > 0.1
    um <- if (any(from) && any(to)) {
        mean(RANN::nn2(50 * x$xy[to, , drop = FALSE], 50 * x$xy[from, , drop = FALSE], k = 1)$nn.dists)
    } else NA
    data.frame(type = type, anchor = anchor, um = um)
}), .id = 'section')

distances <- bind_rows(lapply(macrophages, distance_to, anchor = 'Tumor'),
                       lapply(macrophages, function(m) bind_rows(lapply(c('myCAF', 'iCAF', 'Tumor'), distance_to, anchor = m))))
write.csv(distances, table_file('distances.csv'), row.names = FALSE)

compare_distances <- function(type1, type2, anchor) {
    log_um <- function(type) {
        d <- distances[distances$type == type & distances$anchor == anchor, ]
        log2(d$um[match(names(rctd), d$section)] + 1)
    }
    difference <- log_um(type1) - log_um(type2)
    data.frame(anchor = anchor, type1 = type1, type2 = type2, n = sum(!is.na(difference)),
               mean_difference = mean(difference, na.rm = TRUE), p = t.test(difference)$p.value)
}
# BH within a figure panel: the three comparisons around the IL1B+ macrophages
il1b_panel <- bind_rows(compare_distances('myCAF', 'iCAF', 'M5'), compare_distances('myCAF', 'Tumor', 'M5'),
                        compare_distances('iCAF', 'Tumor', 'M5'))
il1b_panel$q <- p.adjust(il1b_panel$p, 'BH')
distance_tests <- bind_rows(compare_distances('M2', 'M3', 'Tumor'), compare_distances('M4', 'M5', 'Tumor'),
                            compare_distances('myCAF', 'iCAF', 'M3'), il1b_panel)
write.csv(distance_tests, table_file('distance_tests.csv'), row.names = FALSE)
