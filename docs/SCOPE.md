# v1 Scope — Human Cortex Marker Checker

## In Scope (v1)
- **Species & tissue:** Adult human cerebral cortex only.
- **Gene identifiers:** HGNC gene symbols (reference markers harmonized to current HGNC symbols via `HGNChelper` during table construction; user inputs matched case-insensitively).
- **Inputs:** Pasted HGNC gene symbols (comma-, semicolon-, or whitespace-separated), stringency tier (`stringent` top 100/source vs. `lenient` top 500/source), minimum source agreement (`≥ 1`, `≥ 2`, or `≥ 3`), and editable background gene universe size (default `N = 20,000`).
- **Outputs:** Pooled per-cell-type one-sided Fisher's exact test overlap (expected vs. observed, `% of input`, odds ratio, raw p-value, BH-adjusted FDR), significance-highlighted `DT` summary table, `ggplot2` `-log10(padj)` bar plot, gene-level matched detail table with `n_sources_agree / max_possible_sources` ratios, and CSV downloads.
- **References:** 4 harmonized, versioned human cortex cell-type marker sets (`bretigea`, `mathys_2019`, `hpa_brain_sn`, `allen_mtg`) with `^MT-|^RPL|^RPS` housekeeping genes removed (`14,240` rows, `6,873` unique genes).

## Out of Scope (v1)
- Optional `up` / `down` (`log2FC`) direction-consistency checks *(planned for v2)*
- Custom uploaded tested-background gene lists *(planned for v2)*
- In-app `HGNChelper` alias auto-mapping on user input *(planned for v2)*
- Per-reference separate Fisher's exact tests and PNG/PDF figure export button *(planned for v2)*
- Mouse or other non-human species
- Non-cortical brain regions
- User-uploaded marker reference sets
- User accounts, logins, or databases