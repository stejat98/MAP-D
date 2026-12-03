# MAP-D: Metabolic Atlas of the Proteome in Diabetes

Interactive companion to *"A proteomic atlas links cardiometabolic hallmarks across
glycemic groups to genetic evidence and semaglutide response"* (Tangirala, Isaac,
Gehad, ... Tierney & Patel).

Live app: https://chiragjp-mapd.share.connect.posit.cloud/

Sections follow the manuscript: atlas (per pooled SD, heterogeneity, profile
correlations) -> semaglutide trials (STEP 1 and STEP 2, designated contrasts) ->
genetic evidence (MR in both directions, HbA1c instrument sets, colocalization) ->
evidence tiers -> incident CAD (Cox models C1 to C4) -> DrugBank -> protein explorer.

## Files

| File | Purpose |
|---|---|
| `Data_S1.xlsx` | Data S1 of the revised manuscript, the single source of truth. |
| `build_data.R` | Converts `Data_S1.xlsx` to `data/mapd.rds` and checks headline numbers against the manuscript. |
| `data/mapd.rds` | Pre-built data bundle the app reads. |
| `plots.R` | Figure builders (plotly). |
| `app.R` | The Shiny app (bslib navbar). |
| `manifest.json` | Package and file manifest for Posit Connect Cloud. |
| `SUPP_TABLE_1_05_20_2026.xlsx` | Workbook used by the submission version (git tag `app-submission-v1`). |

## Rebuild the data

```r
Rscript build_data.R      # writes data/mapd.rds, prints sanity checks
```

After any change to `app.R`, `plots.R` or `data/mapd.rds`, update the file
checksums in `manifest.json` (for example with `rsconnect::writeManifest()`).

## Run locally

```r
Rscript -e "shiny::runApp('.', port = 7654, launch.browser = TRUE)"
```

Packages: shiny, bslib, plotly, DT, dplyr, tidyr, stringr, ggplot2 (plus readxl
for `build_data.R`).

## Deploy

Pushing to `main` republishes the app on Posit Connect Cloud.

## Revert to the submission version

```bash
git checkout app-submission-v1 -- app/
```
