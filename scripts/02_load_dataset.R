#####################################
# 2. Build the microeco dataset (sourced by scripts 03-06)
#####################################
# Reads the ASV table and taxonomy from script 01, joins the sample
# metadata, removes non-prokaryotic and organelle reads, and assigns each
# site to a water type.

suppressPackageStartupMessages({
  library(magrittr)
  library(car)
  library(tidyverse)
  library(microeco)
  library(SRS)
  library(ggrepel)
  library(patchwork)
  library(ggpubr)
  library(FSA)
})

dir.create("figures", showWarnings = FALSE)
dir.create("results", showWarnings = FALSE)

# Helpers for saving outputs
save_fig <- function(plot, name, width = 10, height = 6) {
  ggsave(file.path("figures", paste0(name, ".png")), plot, width = width, height = height, dpi = 300, bg = "white")
}
save_stats <- function(x, name) {
  capture.output(print(x), file = file.path("results", paste0(name, ".txt")))
  invisible(x)
}

asv_table <- read_tsv("ASV_count_table.tsv", show_col_types = FALSE) %>%
  column_to_rownames("ASV_ID")

asv_taxonomy <- read_tsv("ASV_taxonomy_table.tsv", show_col_types = FALSE) %>%
  column_to_rownames("ASV_ID") %>%
  tidy_taxonomy() %>%
  mutate(across(everything(), ~ gsub("_[0-9]+$", "", .)))

mdata <- read.csv("metadata.csv") %>%
  select(c("sample", "salinity", "date", "temperature_degC", "season", "date_short",
           "nitrite_uM", "nitrite_plus_nitrate_uM", "phosphate_uM", "silicate_uM", "Site")) %>%
  column_to_rownames("sample")

mdata$date <- factor(mdata$date_short,
                     levels = c("Jul-24", "Nov-24", "Jan-25", "Aug-25", "Nov-25", "Feb-26"))

# Sites grouped by position along the estuary and salinity
mdata <- mdata %>%
  mutate(water_type = case_when(
    Site %in% c("Woodmills", "Cobden-Bridge") ~ "freshwater",
    Site %in% c("Northam-Bridge", "Nature-Reserve") ~ "brackish",
    Site %in% c("Itchen-Bridge", "Empress-Dock") ~ "marine"
  ))
mdata$water_type <- factor(mdata$water_type, levels = c("freshwater", "brackish", "marine"))

dataset <- microtable$new(sample_table = mdata, otu_table = asv_table, tax_table = asv_taxonomy)

# Keep Bacteria and Archaea; remove mitochondria and chloroplasts
dataset$tax_table <- dataset$tax_table %>%
  base::subset(domain == "d__Archaea" | domain == "d__Bacteria")
dataset$filter_pollution(taxa = c("mitochondria", "chloroplast"))
dataset$tidy_dataset()

season_colours <- c("autumn" = "dodgerblue", "summer" = "indianred2", "winter" = "green3")
