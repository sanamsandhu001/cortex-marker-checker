# v1 Scope — Human Cortex Marker Checker

## In Scope (v1)
- **Species & tissue:** Human cerebral cortex only.
- **Gene identifiers:** HGNC gene symbols only (outdated aliases mapped via `HGNChelper` / `org.Hs.eg.db`).
- **Inputs:** Pasted gene symbols, optional direction (`up` / `down`), optional background list of all tested genes.
- **Outputs:** Per-cell-type and per-reference Fisher's exact test overlap (BH-adjusted FDR), direction-consistency score, multi-reference agreement flag, CSV and figure download.
- **References:** 3–4 curated, versioned human cortex cell-type marker sets (`stringent` and `lenient` tiers).

## Out of Scope (v1)
- Mouse or other non-human species
- Non-cortical brain regions
- User-uploaded marker reference sets
- User accounts, logins, or databases
