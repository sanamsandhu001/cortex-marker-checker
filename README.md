# Human Cortex Marker Checker (v1)

An interactive **R Shiny** application for fast, multi-reference cell-type enrichment checking of adult human cortex gene lists. Paste any list of HGNC gene symbols (bulk RNA-seq DEGs, WGCNA module hubs, spatial imaging-transcriptomics hits, or scRNA-seq/snRNA-seq cluster markers) to test enrichment across **4 harmonized human cortex reference datasets** simultaneously.

---

## Why Use This Tool?

Most existing cell-type tools are either sprawling multi-tissue databases with noisy, unharmonized labels or single-study atlases that require browsing genes one by one. **Human Cortex Marker Checker (v1)** acts as a lightweight, transparent consensus auditor:

* **Strict 7-type cortical vocabulary** (`excitatory_neuron`, `inhibitory_neuron`, `astrocyte`, `microglia`, `oligodendrocyte`, `opc`, `endothelial`, plus `neuron_pooled` from BRETIGEA) with HGNC symbol harmonization (`HGNChelper`).
* **Housekeeping noise removed:** Mitochondrial and ribosomal genes (`^MT-|^RPL|^RPS`) are filtered out of the master reference table (`14,240` rows; `6,873` unique genes).
* **Honest cross-source agreement (`max_possible_sources`):** Explicitly displays how many references *could* detect each cell type—so `3/3` agreement in `endothelial` is clearly distinguished from `3/4` in `astrocyte`.
* **Tiered stringency checks:** Toggle live between **`Stringent` (top 100 markers/source)** and **`Lenient` (top 500 markers/source)** plus minimum source-agreement thresholds (`≥ 1`, `≥ 2`, or `≥ 3` sources).
* **Publication-ready outputs:** One-sided Fisher's exact test with Benjamini-Hochberg FDR correction (`padj`), expected-vs-observed overlap counts, `% of input`, significance-highlighted `DT` tables, a `ggplot2` horizontal bar plot (`-log10(padj)`), and raw CSV export handlers.

---

## Reference Datasets

| Source ID | Reference | Modality / Notes | Cell Types Covered |
| :--- | :--- | :--- | :--- |
| **`bretigea`** | BRETIGEA | Meta-analysis consensus benchmark | Glia (`astrocyte`, `microglia`, `oligodendrocyte`, `opc`), `endothelial`, `neuron_pooled` |
| **`mathys_2019`** | Mathys et al. (2019) | Human prefrontal cortex snRNA-seq (`no.pathology.mean` controls) | Glia, `excitatory_neuron`, `inhibitory_neuron` *(no `endothelial`)* |
| **`hpa_brain_sn`** | Human Protein Atlas (Siletti et al., 2023) | Single-nuclei brain `nCPM` | All 7 harmonized cortical cell types |
| **`allen_mtg`** | Allen Institute Human Cortex | Middle temporal gyrus SMART-seq trimmed means (121 clusters collapsed to 7 types) | All 7 harmonized cortical cell types |

**Maximum possible sources (`max_possible_sources`):**
* **4:** `astrocyte`, `microglia`, `oligodendrocyte`, `opc`
* **3:** `endothelial`, `excitatory_neuron`, `inhibitory_neuron`
* **1:** `neuron_pooled`

---

## Comparison with Related Tools

| Tool / Resource | Scope | How This App Differs |
| :--- | :--- | :--- |
| **CellMarker 3.0** | 3,190+ cell types across 482 tissues | Strictly focused on harmonized adult human cortex with `^MT-|^RPL|^RPS` noise removed. |
| **WebCSEA** | Broad multi-tissue enrichment | Exposes exact `n_sources_agree / max_possible_sources` ratios and live `Stringent` vs. `Lenient` sensitivity toggling. |
| **HPA Brain / Allen Brain Map / CELLxGENE** | Single-gene / single-atlas browsers | Tests an entire pasted gene list across 4 independent references simultaneously via Fisher's exact test. |
| **BRETIGEA** (R package) | Bulk deconvolution & pooled neuron markers | Wraps BRETIGEA with `mathys_2019`, `hpa_brain_sn`, and `allen_mtg` in a no-code UI that splits excitatory and inhibitory neurons. |
| **MAGMA / EWCE** | Command-line GWAS/SNP enrichment | Lightweight HGNC gene-list input with zero SNP-to-gene preprocessing. |

---

## Repository Structure

```text
cortex-marker-checker/
├── app.R                          # R Shiny application (UI, Fisher's test, ggplot2, DT, CSV export)
├── data/
│   ├── markers_master.rds         # Cleaned master reference table (14,240 rows, 6,873 unique genes)
│   └── markers_master.csv         # CSV export of the master table
├── docs/
│   └── sources.md                 # Reference dataset documentation
├── scripts/
│   ├── 01_prepare_bretigea.R
│   ├── 02_prepare_mathys2019.R
│   ├── 03_prepare_hpa.R
│   ├── 04_prepare_allen_mtg.R
│   └── 05_build_master_table.R    # Combines sources, strips MT-/RPL/RPS, adds max_possible_sources
└── README.md

```

## Required Packages
```r
pkgs <- c("shiny", "dplyr", "readr", "DT", "ggplot2")
install.packages(setdiff(pkgs, rownames(installed.packages())))

```
 
## License 
Released under the MIT License (see LICENSE)

## Live app: 
https://connect.posit.cloud/sanamsandhu001/content/01a2a200-7968-7b77-cde8-f794174c9375
