# Marker Reference Sources (v1)

This file tracks the 4 independent human cortex cell-type marker sources selected for v1 of `cortex-marker-checker`.

| Source ID | Resource / Citation | Cortex Region / Context | Expected Format | License / Access Notes | Status |
| :--- | :--- | :--- | :--- | :--- | :--- |
| `bretigea` | BRETIGEA (CRAN R package) | Consensus human brain | Built-in R data frame (`markers_df_human_brain`) | Open CRAN package; verify package license on install | Planned |
| `allen_mtg` | Allen Institute Cell Types Database (`MTG - 10x SEA-AD (2022)` / `M1 - 10x (2020)`) | Human middle temporal gyrus / primary motor cortex | Downloadable tabular / CSV via brain-map.org | Allen Institute open citation policy; verify terms | Planned |
| `grubman_2019` | Grubman et al., *Nature Neuroscience* (2019); `GSE138852` | Human entorhinal cortex (AD & control, 13,214 nuclei) | Supplementary marker tables / HCA export | CC BY 4.0 (Human Cell Atlas Data Release Policy) | Planned |
| `hpa_brain_sn` | Human Protein Atlas — Single-Nuclei Brain Dataset (or Siletti et al. 2023) | Adult human brain / cerebral cortex | Downloadable TSV/CSV | Open access with attribution | Planned |

## Shared Cell-Type Vocabulary (v1)
All sources will be mapped to 7 standardized labels:
- `excitatory_neuron`
- `inhibitory_neuron`
- `astrocyte`
- `microglia`
- `oligodendrocyte`
- `opc`
- `endothelial`

## Harmonization Rules (to implement in Milestone 2)
1. Update outdated gene aliases to current HGNC symbols using `HGNChelper` / `org.Hs.eg.db`.
2. Remove genes assigned to more than one cell type within the same source.
3. Define two tiers per source: `stringent` (e.g., top 100 by specificity metric) and `lenient` (e.g., top 500 by specificity metric).
4. Export one tidy table: `gene | cell_type | source | tier | specificity_metric`.
