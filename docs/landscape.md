# Landscape Check — Human Cortex Marker Checkers

| Tool | Type / Interface | What It Does | Where It Differs from v1 |
| :--- | :--- | :--- | :--- |
| **EWCE** (`Bioconductor` / GitHub) | R package (code required) | Expression-weighted cell-type enrichment using bootstrap permutation against a `CellTypeDataset` (CTD) from snRNA-seq. Includes `fix_bad_hgnc_symbols()`. | Requires R coding, runs against one CTD at a time (defaulting to mouse cortex/hippocampus), and lacks a no-code UI with multi-reference agreement flags or disease-direction checks. |
| **BRETIGEA** (CRAN) | R package (code required) | Consensus brain cell-type marker sets and relative cell-type proportion estimation in bulk brain tissue. | Built for bulk deconvolution in R scripts rather than auditing a pasted DE gene list with Fisher's exact tests, direction checks, and downloadable reports. |
| **PanglaoDB / CellMarker** | Web databases | Curated catalogs of canonical cell-type markers across tissues and species. | Reference lookup databases, not statistical enrichment or direction-consistency checkers for a user's DE list. |
| **Seurat / Symphony / SingleR** | R packages | Reference-based annotation tools mapping scRNA-seq/snRNA-seq clusters to labeled atlases. | Operate on full single-cell count matrices rather than a pasted list of bulk DE gene symbols. |

## v1 Positioning
A fast, no-code bulk DE composition auditor for human cortex that combines **multi-reference marker agreement**, **direction-consistency checks**, and **explicit tested-background guardrails** in one interface.
