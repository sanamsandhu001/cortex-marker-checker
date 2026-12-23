library(readr)
library(dplyr)
library(tidyr)
library(HGNChelper)

# 1. Load Allen human cortex trimmed means table
allen_raw <- read_csv(
  "data/allen_human_cortex_trimmed_means.csv",
  show_col_types = FALSE
)

# 2. Reshape to long format & map cluster prefixes to our 7-type vocabulary
prefix_map <- c(
  Exc   = "excitatory_neuron",
  Inh   = "inhibitory_neuron",
  Astro = "astrocyte",
  Oligo = "oligodendrocyte",
  Endo  = "endothelial",
  Micro = "microglia",
  OPC   = "opc"
)

allen_long <- allen_raw |>
  rename(gene_raw = feature) |>
  pivot_longer(
    cols = -gene_raw,
    names_to = "cluster",
    values_to = "expr"
  ) |>
  mutate(prefix = sub(" .*", "", cluster)) |>
  filter(
    !is.na(gene_raw), gene_raw != "",
    !is.na(expr),
    prefix %in% names(prefix_map)
  ) |>
  mutate(cell_type = unname(prefix_map[prefix])) |>
  # Collapse multiple subclusters (e.g., 56 Exc -> 1 mean profile)
  summarise(expr = mean(expr, na.rm = TRUE), .by = c(gene_raw, cell_type))

# 3. Harmonize HGNC symbols
hgnc_check <- HGNChelper::checkGeneSymbols(
  allen_long$gene_raw,
  unmapped.as.na = FALSE,
  species = "human"
)

allen_hgnc <- allen_long |>
  mutate(gene = toupper(trimws(hgnc_check$Suggested.Symbol))) |>
  filter(!is.na(gene), gene != "") |>
  summarise(expr = mean(expr, na.rm = TRUE), .by = c(gene, cell_type))

message(
  "Unique raw symbols updated: ",
  length(setdiff(unique(allen_long$gene_raw), unique(allen_hgnc$gene)))
)

# 4. Pivot to wide matrix (genes x 7 cell types) to compute specificity
expr_wide <- allen_hgnc |>
  pivot_wider(names_from = cell_type, values_from = expr, values_fill = 0)

cell_cols <- unname(prefix_map)
mat <- as.matrix(expr_wide[, cell_cols])
rownames(mat) <- expr_wide$gene

# log2 fold-enrichment vs. mean of the other 6 cell types (pseudocount = 0.1)
spec_list <- lapply(cell_cols, function(ct) {
  other_cols <- setdiff(cell_cols, ct)
  mean_other <- rowMeans(mat[, other_cols, drop = FALSE])
  log2_fe    <- log2((mat[, ct] + 0.1) / (mean_other + 0.1))
  tibble(
    gene               = rownames(mat),
    cell_type          = ct,
    expr_in_cell       = mat[, ct],
    specificity_metric = as.numeric(log2_fe)
  ) |>
    filter(expr_in_cell > 0.1, specificity_metric > 0.5)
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
allen_tidy <- bind_rows(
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
    source             = "allen_mtg",
    tier               = tier,
    specificity_metric = specificity_metric
  )

# 7. Sanity check & save
print(table(allen_tidy$cell_type, allen_tidy$tier))

write_csv(allen_tidy, "data/markers_allen_mtg.csv")
saveRDS(allen_tidy, "data/markers_allen_mtg.rds")