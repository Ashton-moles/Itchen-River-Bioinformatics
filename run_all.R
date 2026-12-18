# Run the whole analysis from raw reads to figures.
# Open the project folder in RStudio (or setwd() to it) and run:
#   source("run_all.R")
# Each script can also be run on its own once script 01 has produced the
# ASV and taxonomy tables.

scripts <- c(
  "scripts/01_dada2_taxonomy.R",
  "scripts/03_alpha_diversity.R",
  "scripts/04_beta_diversity.R",
  "scripts/05_community_composition.R",
  "scripts/06_environment.R",
  "scripts/07_readme_figures.R"
)
for (s in scripts) {
  message("\n=== Running ", s, " ===")
  source(s, local = new.env())
}
message("\nDone. Figures are in figures/ (README figures in figures/readme/) and statistics in results/.")
