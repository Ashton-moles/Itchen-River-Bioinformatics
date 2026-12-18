# Install every package the analysis needs. Run once.

cran_packages <- c(
  "tidyverse", "dplyr", "magrittr", "microeco", "SRS", "ggrepel", "patchwork",
  "ggpubr", "FSA", "car", "vegan", "BiocManager"
)
missing <- setdiff(cran_packages, rownames(installed.packages()))
if (length(missing) > 0) install.packages(missing)

bioc_packages <- c("dada2", "DECIPHER")
missing_bioc <- setdiff(bioc_packages, rownames(installed.packages()))
if (length(missing_bioc) > 0) BiocManager::install(missing_bioc, ask = FALSE)
