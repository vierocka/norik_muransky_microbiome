# NORMA — NORik of Muráň Microbiome Atlas (R Shiny app)


Online: https://veve-norma.share.connect.posit.cloud (Posit Connect Cloud, custom name `norma`). Redeploy after changes: `rsconnect::deployApp("shiny_app", appFiles = c("app.R", "data", "renv.lock"))`.

Skin microbiota of 12 Norik of Muráň mares × 8 body sites.

- **Home**: Search · Comparisons (herd view) · Samples (per mare) · Contacts; bottom bar Home / Return
- **Search**: any taxon from phylum to SILVA species; full or partial names and abbreviations (E. coli, Ecoli, S. aureus,
  staph). Shows the body map, values per body site and per swab, and the significant ground-contact vs elevated
  results for the taxon and related families/genera. Link form: `?q=Deinococcus`
- **Body map / Ground vs elevated / Per mare / Statistics**: results as in the manuscript

```r
Rscript shiny_app/prepare_data.R      # once, after the analysis scripts (writes shiny_app/data/*.parquet)
shiny::runApp("shiny_app")
```

Packages: shiny, bslib, plotly, DT, arrow, dplyr, tidyr, jsonlite (prepare_data.R also needs vegan).
Contacts: edit `CONTACT` at the top of `app.R`.

The ground-vs-elevated comparison marks families that stay in the concordant set with all ALDEx2 variants as *stable* (volcano colour, table column; taxon search). Assessed for families only (script 03c).
