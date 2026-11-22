# Render all analysis notebooks in order into docs/. Run from the repository root.
notebooks <- c(
  "01_preprocessing_qc.Rmd",
  "02_dma_cases_vs_controls.Rmd",
  "03_dma_cases_vs_siblings.Rmd",
  "04_concordance_contrasts.Rmd",
  "05_fibroblast_rnaseq.Rmd",
  "06_sorted_blood_rnaseq.Rmd",
  "07_cross_omics_overlap.Rmd",
  "08_epigenetic_clocks_clinical.Rmd",
  "09_figures.Rmd",
  "10_supplementary_tables.Rmd"
)

dir.create(here::here("docs"), showWarnings = FALSE)
for (nb in notebooks) {
  message("Rendering ", nb)
  rmarkdown::render(
    input         = here::here("analysis", nb),
    output_dir    = here::here("docs"),
    knit_root_dir = here::here(),
    envir         = new.env(),
    quiet         = TRUE
  )
}
