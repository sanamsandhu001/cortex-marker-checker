library(BRETIGEA)
library(dplyr)
library(readr)
library(HGNChelper)

raw_bret <- BRETIGEA::markers_df_human_brain |>
  as_tibble()

# 1. Load built-in human brain markers from BRETIGEA
raw_bret <- BRETIGEA::markers_df_human_brain |>
  as_tibble()

# Quick inspect: confirm column names & cell-type labels
print(head(raw_bret))
print(table(raw_bret$cell))

# 2. Map to our shared v1 vocabulary
# Note: BRETIGEA pools neurons as "neu" rather than splitting excitatory/inhibitory
cell_map <- c(
  ast = "astrocyte",
  end = "endothelial",
  mic = "microglia",
  neu = "neuron_pooled",  # documented caveat in data/README.md
  oli = "oligodendrocyte",
  opc = "opc"
)

# 3. Harmonize gene symbols with HGNChelper
hgnc_check <- HGNChelper::checkGeneSymbols(
  raw_bret$markers,
  unmapped.as.na = FALSE,
  species = "human"
)

bret_clean <- raw_bret |>
  mutate(
    gene_raw = markers,
    gene = toupper(trimws(hgnc_check$Suggested.Symbol)),
    cell_type = unname(cell_map[cell])
  ) |>
  mutate(
    # BRETIGEA rows are pre-ranked in order of specificity within each cell type
    rank_in_cell = row_number(),
    .by = cell
  ) |>
  filter(!is.na(gene), gene != "", !is.na(cell_type))

# 4. Log how many symbols changed
n_updated <- sum(bret_clean$gene_raw != bret_clean$gene, na.rm = TRUE)
message("HGNC aliases updated: ", n_updated)

# 5. Remove any gene assigned to >1 cell type within BRETIGEA
multi_type_genes <- bret_clean |>
  distinct(gene, cell_type) |>
  count(gene) |>
  filter(n > 1) |>
  pull(gene)

message("Multi-cell-type genes dropped: ", length(multi_type_genes))

bret_unique <- bret_clean |>
  filter(!gene %in% multi_type_genes) |>
  arrange(cell_type, rank_in_cell) |>
  # Keep one row per gene-cell_type pair (highest rank if duplicate after alias update)
  distinct(gene, cell_type, .keep_all = TRUE)

# 6. Create stringent (top 100) and lenient (top 500) tiers
#    Use negative rank as specificity_metric so higher = more specific
bret_tidy <- bind_rows(
  bret_unique |>
    group_by(cell_type) |>
    slice_head(n = 100) |>
    mutate(tier = "stringent"),
  bret_unique |>
    group_by(cell_type) |>
    slice_head(n = 500) |>
    mutate(tier = "lenient")
) |>
  ungroup() |>
  transmute(
    gene = gene,
    cell_type = cell_type,
    source = "bretigea",
    tier = tier,
    specificity_metric = -rank_in_cell
  )

# 7. Sanity check counts per tier and cell type
print(table(bret_tidy$cell_type, bret_tidy$tier))

# 8. Save intermediate harmonized table
dir.create("data", showWarnings = FALSE)
write_csv(bret_tidy, "data/markers_bretigea.csv")
saveRDS(bret_tidy, "data/markers_bretigea.rds")