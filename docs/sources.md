# Reference Dataset Sources (`v1`)

All four reference datasets in **Human Cortex Marker Checker (v1)** were harmonized to a controlled 7-type adult human cortex vocabulary (`excitatory_neuron`, `inhibitory_neuron`, `astrocyte`, `microglia`, `oligodendrocyte`, `opc`, `endothelial`, plus `neuron_pooled` from `bretigea`), mapped to current **HGNC** gene symbols via `HGNChelper`, ranked within each source into **`stringent` (top 100/source)** and **`lenient` (top 500/source)** tiers, and filtered to remove mitochondrial and ribosomal housekeeping genes (`^MT-|^RPL|^RPS`).

The resulting master table (`data/markers_master.rds` and `.csv`) contains **14,240 rows** and **6,873 unique genes**.

---

## 1. Included Reference Datasets

| Source ID | Primary Reference | Data Modality & Subset Used | Specificity Metric | Cell Types Covered |
| :--- | :--- | :--- | :--- | :--- |
| **`bretigea`** | McKenzie et al. (2018), *Scientific Reports* (`BRETIGEA` R package) | Meta-analysis consensus brain cell-type markers | Native marker specificity score | `astrocyte`, `microglia`, `oligodendrocyte`, `opc`, `endothelial`, `neuron_pooled` |
| **`mathys_2019`** | Mathys et al. (2019), *Nature* | Human prefrontal cortex snRNA-seq (`no.pathology.mean` control subset only) | `log2` fold-enrichment over other cell types | `excitatory_neuron`, `inhibitory_neuron`, `astrocyte`, `microglia`, `oligodendrocyte`, `opc` *(no `endothelial`)* |
| **`hpa_brain_sn`** | Human Protein Atlas / Siletti et al. (2023), *Science* | Human brain single-nuclei RNA-seq (`nCPM`) | `log2` fold-enrichment over other cell types | All 7 harmonized cortical cell types |
| **`allen_mtg`** | Allen Institute for Brain Science (Human MTG) | Middle temporal gyrus SMART-seq trimmed means (121 clusters collapsed to 7 types) | `log2` fold-enrichment over other cell types | All 7 harmonized cortical cell types |

---

## 2. Cross-Source Agreement Denominators (`max_possible_sources`)

Because not every reference contains `endothelial` cells or separates excitatory from inhibitory neurons, raw agreement counts (`n_sources_agree`) are paired with `max_possible_sources` in `markers_master.rds`:

* **`4` possible sources:** `astrocyte`, `microglia`, `oligodendrocyte`, `opc`
* **`3` possible sources:** `endothelial` (absent in `mathys_2019`), `excitatory_neuron` & `inhibitory_neuron` (pooled in `bretigea`)
* **`1` possible source:** `neuron_pooled` (`bretigea` only)

---

## 3. Quality Control & Filtering Notes

* **HGNC Harmonization:** All raw gene symbols were standardized using `HGNChelper` prior to cross-source aggregation.
* **Housekeeping Removal:** A total of 29 rows matching `^MT-|^RPL|^RPS` (4 in `stringent`, 25 in `lenient`) were removed in `scripts/05_build_master_table.R` to prevent ribosomal/mitochondrial noise from inflating enrichment hits.
* **Within-Source Ranking:** Because specificity metrics differ across studies (native meta-analysis score vs. `log2` fold-enrichment), tiers are defined by rank *within* each source rather than by pooling raw score values across sources.
* **Enrichment Background:** The Shiny app (`app.R`) uses a default background universe of `N = 20,000` genes for one-sided Fisher's exact tests (editable in the sidebar) with Benjamini-Hochberg FDR adjustment (`padj`).

---

## 4. Processing Scripts

* `scripts/01_prepare_bretigea.R`
* `scripts/02_prepare_mathys2019.R`
* `scripts/03_prepare_hpa.R`
* `scripts/04_prepare_allen_mtg.R`
* `scripts/05_build_master_table.R` — merges all four sources, filters `^MT-|^RPL|^RPS`, computes `n_sources_agree`, and attaches `max_possible_sources`.