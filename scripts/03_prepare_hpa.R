library(readr)
library(dplyr)
library(tidyr)
library(HGNChelper)

# 1. Load HPA single-nuclei brain cell-type group table
hpa_raw <- read_tsv(
  "data/rna_single_nuclei_cell_type_group.tsv",
  show_col_types = FALSE
)

# 2. Map HPA cell-type groups to our shared v1 7-type vocabulary
cell_map <- c(
  "excitatory"                       = "excitatory_neuron",
  "inhibitory"                       = "inhibitory_neuron",
  "astrocytes"                       = "astrocyte",
  "microglia"                        = "microglia",
  "oligodendrocytes"                 = "oligodendrocyte",
  "oligodendrocyte progenitor cells" = "opc",
  "vascular endothelial cells"       = "endothelial"
)

hpa_sub <- hpa_raw |>
  transmute(
    gene_raw = as.character(`Gene name`),
    cell_raw = tolower(trimws(as.character(`Cell type group`))),
    ncpm     = as.numeric(nCPM)
  ) |>
  filter(
    !is.na(gene_raw), gene_raw != "",
    !is.na(ncpm),
    cell_raw %in% names(cell_map)
  ) |>
  mutate(cell_type = unname(cell_map[cell_raw]))

# 3. Harmonize HGNC symbols
hgnc_check <- HGNChelper::checkGeneSymbols(
  hpa_sub$gene_raw,
  unmapped.as.na = FALSE,
  species = "human"
)

hpa_hgnc <- hpa_sub |>
  mutate(gene = toupper(trimws(hgnc_check$Suggested.Symbol))) |>
  filter(!is.na(gene), gene != "") |>
  summarise(ncpm = mean(ncpm, na.rm = TRUE), .by = c(gene, cell_type))

message(
  "Unique raw symbols updated: ",
  length(setdiff(unique(hpa_sub$gene_raw), unique(hpa_hgnc$gene)))
)

# 4. Pivot to wide matrix (genes x 7 cell types) to compute specificity
expr_wide <- hpa_hgnc |>
  pivot_wider(names_from = cell_type, values_from = ncpm, values_fill = 0)

cell_cols <- unname(cell_map)
mat <- as.matrix(expr_wide[, cell_cols])
rownames(mat) <- expr_wide$gene

# log2 fold-enrichment vs. mean of the other 6 cell types (pseudocount = 1 nCPM)
spec_list <- lapply(cell_cols, function(ct) {
  other_cols <- setdiff(cell_cols, ct)
  mean_other <- rowMeans(mat[, other_cols, drop = FALSE])
  log2_fe    <- log2((mat[, ct] + 1) / (mean_other + 1))
  tibble(
    gene               = rownames(mat),
    cell_type          = ct,
    ncpm_in_cell       = mat[, ct],
    specificity_metric = as.numeric(log2_fe)
  ) |>
    # Require meaningful expression (>= 1 nCPM) and enrichment (log2FE > 1)
    filter(ncpm_in_cell >= 1, specificity_metric > 1)
})

spec_df <- bind_rows(spec_list)

# 5. Assign each gene strictly to its single highest-specificity cell type
best_cell <- spec_df |>
  group_by(gene) |>
  slice_max(order_by = specificity_metric, n = 1, with_ties = TRUE) |>
  mutate(n_ties = n()) |>
  ungroup()

tied_genes <- best_cell |>
  filter(n_ties > 1) |>
  distinct(gene) |>
  pull(gene)

message("Multi-cell-type tied genes dropped: ", length(tied_genes))

df_unique <- best_cell |>
  filter(n_ties == 1) |>
  arrange(cell_type, desc(specificity_metric))

# 6. Create stringent (top 100) and lenient (top 500) tiers
hpa_tidy <- bind_rows(
  df_unique |>
    group_by(cell_type) |>
    slice_head(n = 100) |>
    mutate(tier = "stringent"),
  df_unique |>
    group_by(cell_type) |>
    slice_head(n = 500) |>
    mutate(tier = "lenient")
) |>
  ungroup() |>
  transmute(
    gene               = gene,
    cell_type          = cell_type,
    source             = "hpa_brain_sn",
    tier               = tier,
    specificity_metric = specificity_metric
  )

# 7. Sanity check & save
print(table(hpa_tidy$cell_type, hpa_tidy$tier))

write_csv(hpa_tidy, "data/markers_hpa.csv")
saveRDS(hpa_tidy, "data/markers_hpa.rds")