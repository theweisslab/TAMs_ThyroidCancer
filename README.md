# Macrophage populations in thyroid cancer

Analysis code for the macrophage populations of papillary (PTC) and anaplastic (ATC) thyroid carcinoma:
single-cell RNA-seq atlas, bulk RNA-seq and 10x Visium.


## Scripts

Run from the repository root, in this order, e.g. `Rscript code/01_myeloid_clustering.R`.
Every script reads `code/00_setup.R` (paths, cluster names, shared helpers).

| Script | Analysis | R environment |
|---|---|---|
| `01_myeloid_clustering.R` | fastMNN integration and clustering of the myeloid cells, reassignment by silhouette width | Seurat 5 |
| `02_annotate_cells.R` | names of the myeloid populations, CD4 T / CD8 T / Treg labels, annotated atlas | main |
| `03_markers_and_scores.R` | marker genes, scores of published macrophage signatures | main |
| `04_signatures_and_ranking.R` | signature genes of each population, gene ranking for GSEA | Seurat 5 |
| `05_gsea.R` | gene set enrichment, MSigDB C5 | main |
| `06_composition_sccomp.R` | composition across histologies | sccomp / miloR |
| `07_milo.R` | differential abundance of cell neighbourhoods | sccomp / miloR |
| `08_pseudobulk_atc_vs_ptc.R` | ATC vs PTC differential expression, cytokine genes by cell type | main |
| `09_cellchat.R` | ligand-receptor interactions in PTC and in ATC | main |
| `10_bulk_deconvolution.R` | cell type fractions of the VUMC/UW and TCGA THCA cohorts | BayesPrism |
| `11_bulk_by_diagnosis.R` | macrophage fractions and marker genes, MNG vs PTC vs ATC | main |
| `12_spatial_rctd.R` | deconvolution of the Visium sections | main |
| `13_spatial_colocalization.R` | colocalization and distances between cell types | main |

Tables are written to `results/tables/` and R objects to `results/objects/`.


## Environments

| Environment | Packages |
|---|---|
| main | R 4.3.3, Seurat 4.3.0.1, fgsea 1.28.0, edgeR 3.42.4, CellChat 2.1.2, spacexr 2.2.1, RANN, dplyr, ggplot2 |
| Seurat 5 | R 4.4.3, Seurat 5.5.0, SeuratWrappers 0.3.1, batchelor 1.22.0, cluster, presto |
| sccomp / miloR | R 4.5.3, sccomp 2.2.0, miloR |
| BayesPrism | R 4.2.3, BayesPrism 2.0 |

The objects keep the Seurat 4 `Assay` class in every environment. The colocalization score follows


## Input

Data are not part of this repository. The scripts expect these files in `data/` (or in `$DATA_DIR`);
the paths are set in one place, the `input` list of `code/00_setup.R`.

| File | Content |
|---|---|
| `atlas.rds` | Seurat object of the thyroid atlas (Loberg et al. 2026), 423,733 cells. Metadata: `orig.ident`, `Identifier` (sample), `Paper` (study), `Histology`, `Histology_Simplified`, `IA_Broad_Simplified`, `Broad_Labels_CAFs_pEMT_Included` |
| `myeloid_cell_ids.rds` | barcodes of the 54,532 atlas cells annotated as myeloid |
| `t_cells.rds` | Seurat object of the subclustered T cells, with `RNA_snn_res.0.4` |
| `c5.all.v2024.1.Hs.symbols.gmt` | MSigDB v2024.1, C5 |
| `matusiak_2024_cluster_markers.csv` | differential expression table per population of Matusiak et al. 2024: `cluster`, `gene`, `avg_log2FC`, `p_val_adj` |
| `bulk_vumc_counts.tsv`, `bulk_vumc_samples.csv` | VUMC/UW cohort: raw counts (gene symbol in `Feature_gene_name`), and `RNA.ID`, `Diagnosis` per sample |
| `bulk_tcga_thca_counts.tsv` | TCGA THCA: raw counts (STAR), gene symbol in `gene` |
| `visium/<section>.rds` | Seurat object of each Visium section |
| `visium_sections.csv` | `section`, `category` (Pediatric PTC, Adult PTC, PTC/ATC, ATC) |

`gene_sets/ma_2022_macrophage_signatures.tsv` holds the signatures of Ma et al. 2022 and is included.


