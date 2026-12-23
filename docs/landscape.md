# Landscape Check — Human Cortex Marker Checkers

| Tool | Type / Interface | What It Does | Where It Differs from v1 |
| :--- | :--- | :--- | :--- |
| **EWCE** (`Bioconductor` / GitHub) | R package (code required) | Expression-weighted cell-type enrichment using bootstrap permutation against a `CellTypeDataset` (CTD) from snRNA-seq. Includes `fix_bad_hgnc_symbols()`. | Requires R coding, runs against one CTD at a time (often defaulting to mouse cortex/hippocampus), and lacks a no-code UI with multi-reference agreement ratios (`n_sources_agree / max_possible_sources`). |
| **BRETIGEA** (CRAN) | R package (code required) | Consensus brain cell-type marker sets and relative cell-type proportion estimation in bulk brain tissue. | Built for bulk deconvolution in R scripts and pools all neurons together; v1 wraps BRETIGEA alongside `mathys_2019`, `hpa_brain_sn`, and `allen_mtg` in a no-code UI that splits excitatory and inhibitory neurons. |
| **CellMarker / PanglaoDB** | Web databases | Curated catalogs of canonical cell-type markers across many tissues and species. | Broad lookup databases with thousands of unharmonized labels; v1 is strictly locked to 7 harmonized adult human cortex cell types (plus `neuron_pooled`) with `^MT-|^RPL|^RPS` noise stripped out. |
| **WebCSEA** | Web server | General web-based cell-type-specific enrichment across many tissues. | Treats reference sets largely as a black box; v1 exposes exact `n_sources_agree / max_possible_sources` ratios, `Stringent` vs. `Lenient` tier toggles, and downloadable gene-level match tables. |
| **HPA Brain / Allen Brain Map / CELLxGENE** | Web atlases | Interactive browsers for exploring expression of individual genes inside a single reference dataset. | Built for single-gene lookups in one atlas at a time; v1 tests an entire pasted gene list across 4 independent references simultaneously via Fisher's exact test. |
| **Seurat / Symphony / SingleR** | R packages | Reference-based annotation tools mapping scRNA-seq/snRNA-seq clusters to labeled atlases. | Operate on full single-cell count matrices rather than a quick pasted list of HGNC gene symbols. |

## v1 Positioning
A fast, no-code human cortex marker-enrichment auditor that combines **multi-reference agreement tracking with honest denominators (`max_possible_sources`)**, **tiered stringency checks (`Stringent` top 100 vs. `Lenient` top 500)**, **editable background universe Fisher's exact enrichment with FDR highlighting**, and **downloadable CSV reports** in one lightweight interface.

