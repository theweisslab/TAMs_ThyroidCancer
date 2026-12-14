
# macrophage fractions and single marker genes in the VUMC/UW bulk cohort, MNG vs PTC vs ATC
# output: tables/bulk_log_cpm.csv, bulk_tests.csv

source('code/00_setup.R')

marker_genes <- c('FOLR2', 'MARCO', 'CXCL10', 'IL1B')
diagnoses    <- c('MNG', 'PTC', 'ATC')
samples <- read.csv(input$bulk_vumc_samples, check.names = FALSE)    # columns RNA.ID, Diagnosis
samples$RNA.ID <- trimws(samples$RNA.ID)

# ---- 1. log2 CPM after TMM normalization, all benign and malignant diagnoses ----
counts <- read_vumc_counts()
normalized_diagnoses <- c('MNG', 'HT', 'NIFTP', 'PTC', 'PDTC', 'ATC')
counts <- counts[, colnames(counts) %in% samples$RNA.ID[samples$Diagnosis %in% normalized_diagnoses]]
log_cpm <- edgeR::cpm(edgeR::calcNormFactors(edgeR::DGEList(counts)), log = TRUE, prior.count = 2)
log_cpm <- data.frame(sample = colnames(log_cpm), t(log_cpm[marker_genes, ]), check.names = FALSE)
write.csv(log_cpm, table_file('bulk_log_cpm.csv'), row.names = FALSE)

# ---- 2. Kruskal-Wallis, then pairwise Wilcoxon tests with BH correction within each variable ----
compare_diagnoses <- function(d, variables) {
    diagnosis <- samples$Diagnosis[match(d$sample, samples$RNA.ID)]
    keep <- diagnosis %in% diagnoses
    diagnosis <- factor(diagnosis[keep], levels = diagnoses)
    bind_rows(lapply(variables, function(variable) {
        value <- d[[variable]][keep]
        q <- pairwise.wilcox.test(value, diagnosis, p.adjust.method = 'BH', exact = FALSE)$p.value
        pairs <- as.data.frame(as.table(q), responseName = 'q')
        data.frame(variable = variable, group1 = pairs$Var2, group2 = pairs$Var1, q = pairs$q,
                   p_kruskal = kruskal.test(value, diagnosis)$p.value)[!is.na(pairs$q), ]
    }))
}
fractions <- read.csv(table_file('bulk_fractions.vumc.csv'), check.names = FALSE)
write.csv(bind_rows(compare_diagnoses(fractions, macrophage_levels), compare_diagnoses(log_cpm, marker_genes)),
          table_file('bulk_tests.csv'), row.names = FALSE)
