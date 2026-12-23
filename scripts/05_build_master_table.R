library(dplyr)
library(readr)

bret   <- readRDS("data/markers_bretigea.rds")
mathys <- readRDS("data/markers_mathys2019.rds")
hpa    <- readRDS("data/markers_hpa.rds")
allen  <- readRDS("data/markers_allen_mtg.rds")

master_raw <- bind_rows(bret, mathys, hpa, allen) |>
  filter(!grepl("^MT-|^RPL|^RPS", gene))

max_src_map <- c(
  astrocyte         = 4L,
  microglia         = 4L,
  oligodendrocyte   = 4L,
  opc               = 4L,
  endothelial       = 3L,
  excitatory_neuron = 3L,
  inhibitory_neuron = 3L,
  neuron_pooled     = 1L
)

agreement <- master_raw |>
  group_by(gene, cell_type, tier) |>
  summarise(
    n_sources_agree = n_distinct(source),
    sources_list    = paste(sort(unique(source)), collapse = "; "),
    .groups = "drop"
  )

markers_master <- master_raw |>
  left_join(agreement, by = c("gene", "cell_type", "tier")) |>
  mutate(max_possible_sources = unname(max_src_map[cell_type])) |>
  arrange(tier, cell_type, desc(n_sources_agree), source, desc(specificity_metric))

write_csv(markers_master, "data/markers_master.csv")
saveRDS(markers_master, "data/markers_master.rds")

cat("Saved cleaned master table:", nrow(markers_master), "rows,",
    n_distinct(markers_master$gene), "unique genes.\n")