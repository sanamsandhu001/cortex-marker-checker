library(readxl)
library(dplyr)
library(tidyr)
library(readr)
library(purrr)
library(HGNChelper)

path <- "data/mathys_2019_markers.xlsx"

# 1. Map Mathys sheet names to our shared v1 vocabulary
sheet_map <- c(
  Ex  = "excitatory_neuron",
  In  = "inhibitory_neuron",
  Ast = "astrocyte",
  Oli = "oligodendrocyte",
  Opc = "opc",
  Mic = "microglia"
)

# 2. Read gene symbol (...1) and control mean expression (no.pathology.mean...3) from each tab
raw_list <- imap(sheet_map, function(cell_label, sheet_name) {
  df <- read_excel(path, sheet = sheet_name, skip = 1)
  tibble(
    gene_raw = as.character(df[[1]]),
    expr     = suppressWarnings(as.numeric(df[["no.pathology.mean...3"]])),
    cell_type = cell_label
  ) |>
    filter(!is.na(gene_raw), gene_raw != "", !is.na(expr)) |>
    # Average duplicate raw symbols within the same tab if any exist
    summarise(expr = mean(expr, na.rm = TRUE), .by = c(gene_raw, cell_type))
})

mathys_long <- bind_rows(raw_list)
cat("Raw gene counts per cell type:\n")
print(table(mathys_long$cell_type))

# 3. Harmonize HGNC symbols
hgnc_check <- HGNChelper::checkGeneSymbols(
  mathys_long$gene_raw,
  unmapped.as.na = FALSE,
  species = "human"
)

mathys_hgnc <- mathys_long |>
  mutate(gene = toupper(trimws(hgnc_check$Suggested.Symbol))) |>
  filter(!is.na(gene), gene != "") |>
  summarise(expr = mean(expr, na.rm = TRUE), .by = c(gene, cell_type))

message("Unique raw symbols updated: ",
        length(setdiff(unique(mathys_long$gene_raw), unique(mathys_hgnc$gene))))

# 4. Pivot to wide matrix (genes x cell_types) to compute specificity
#    Fill missing (unexpressed/unreported) gene-cell pairs with 0
expr_wide <- mathys_hgnc |>
  pivot_wider(names_from = cell_type, values_from = expr, values_fill = 0)

cell_cols <- unname(sheet_map)
mat <- as.matrix(expr_wide[, cell_cols])
rownames(mat) <- expr_wide$gene

# For each cell type, compute log2 fold-enrichment vs. the mean of the other 5 cell types
# (using a small pseudocount of 0.1 so zero-mean genes don't divide by zero)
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
    # Require positive enrichment and non-trivial expression in the target cell type
    filter(expr_in_cell > 0.1, specificity_metric > 0.5)
})

spec_df <- bind_rows(spec_list)

# 5. Assign each gene strictly to its single highest-specificity cell type
#    (and drop exact ties if any exist)
best_cell <- spec_df |>
  group_by(gene) |>
  slice_max(order_by = specificity_metric, n = 1, with_ties = TRUE) |>
  mutate(n_ties = n()) |>
  ungroup()

tied_genes <- best_cell |> filter(n_ties > 1) |> distinct(gene) |> pull(gene)
message("Multi-cell-type tied genes dropped: ", length(tied_genes))

df_unique <- best_cell |>
  filter(n_ties == 1) |>
  arrange(cell_type, desc(specificity_metric))

# 6. Create stringent (top 100) and lenient (top 500) tiers
mathys_tidy <- bind_rows(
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
    source             = "mathys_2019",
    tier               = tier,
    specificity_metric = specificity_metric
  )

# 7. Sanity check & save
print(table(mathys_tidy$cell_type, mathys_tidy$tier))

write_csv(mathys_tidy, "data/markers_mathys2019.csv")
saveRDS(mathys_tidy, "data/markers_mathys2019.rds")