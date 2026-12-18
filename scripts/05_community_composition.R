#####################################
# 5. Community composition and differentially abundant taxa
#####################################
# Relative abundance at class and family level by water type and season,
# then LEfSe and metagenomeSeq (metastat) to find taxa that differ.

source("scripts/02_load_dataset.R")

# Label unclassified ranks as "uncl. <parent>", e.g. "f__uncl. Rhodobacterales"
tmp <- dataset$tax_table
for (i in 1:nrow(tmp)) {
  if (any(grepl("__$", tmp[i, ]))) {
    matchall <- grep("__$", tmp[i, ])
    tmp[i, matchall] <- paste0(tmp[i, matchall], "uncl. ",
                               gsub(".__", "", tmp[i, matchall[1] - 1]))
  }
}
dataset$tax_table <- tmp
dataset$cal_abund()

# --- Composition by water type and season (Figures 4, 5, 8, 9) -----------------------------
abund_dataset_class <- trans_abund$new(dataset = dataset, taxrank = "class", ntaxa = 12)
abund_dataset_family <- trans_abund$new(dataset = dataset, taxrank = "family", ntaxa = 25)

type_bar <- abund_dataset_class$plot_bar(facet = "water_type", xtext_angle = 45)
type_heat <- abund_dataset_family$plot_heatmap(facet = "water_type", xtext_angle = 45)
season_bar <- abund_dataset_class$plot_bar(facet = "season", xtext_angle = 45)
season_heat <- abund_dataset_family$plot_heatmap(facet = "season", xtext_angle = 45)

save_fig(type_bar, "class_by_water_type", width = 14, height = 7)
save_fig(type_heat, "family_by_water_type", width = 14, height = 8)
save_fig(season_bar, "class_by_season", width = 14, height = 7)
save_fig(season_heat, "family_by_season", width = 14, height = 8)

# --- Freshwater vs marine within each season (Figure 10) ------------------------------------
season_class_bar <- function(s) {
  d <- clone(dataset)
  d$sample_table <- subset(d$sample_table, season == s & water_type %in% c("freshwater", "marine"))
  d$tidy_dataset()
  d$cal_abund()
  trans_abund$new(dataset = d, taxrank = "class", ntaxa = 12)$plot_bar(facet = "water_type", xtext_angle = 45) +
    ggtitle(tools::toTitleCase(s))
}
fresh_marine_by_season <- season_class_bar("winter") / season_class_bar("summer") / season_class_bar("autumn")
save_fig(fresh_marine_by_season, "class_freshwater_vs_marine_by_season", width = 10, height = 14)

# --- metagenomeSeq (metastat) between seasons -------------------------------------------------
metastat_dataset_class <- trans_diff$new(dataset = dataset, method = "metastat", group = "season",
                                         taxa_level = "class", filter_thres = 0.01)
write_tsv(metastat_dataset_class$res_diff, "results/metastat_class_season.tsv")

metastat_dataset_family <- trans_diff$new(dataset = dataset, method = "metastat", group = "date",
                                          taxa_level = "family", filter_thres = 0.01)
write_tsv(metastat_dataset_family$res_diff, "results/metastat_family_date.tsv")

# --- LEfSe (Supplementary Figures 1 and 2) -------------------------------------------------------
lefse_plot <- function(group, level, fill_values = NULL, legend = TRUE) {
  lefse <- trans_diff$new(dataset = dataset, method = "lefse", group = group, alpha = 0.01,
                          lefse_subgroup = NULL, taxa_level = level)
  write_tsv(lefse$res_diff, paste0("results/lefse_", group, "_", level, ".tsv"))
  p <- lefse$plot_diff_abund(use_number = 1:30, plot_type = "barerrorbar",
                             errorbar_addpoint = FALSE, errorbar_color_black = TRUE)
  if (!is.null(fill_values)) {
    p <- p + scale_fill_manual(values = fill_values) + scale_colour_manual(values = fill_values)
  }
  if (legend) {
    p + theme(legend.text = element_text(size = 14), legend.title = element_text(size = 14, face = "bold"))
  } else {
    p + theme(legend.position = "none")
  }
}

season_class <- lefse_plot("season", "class", season_colours, legend = FALSE)
season_family <- lefse_plot("season", "family", season_colours)
save_fig(season_class + season_family, "lefse_season", width = 14, height = 8)

water_class <- lefse_plot("water_type", "class", legend = FALSE)
water_family <- lefse_plot("water_type", "family")
save_fig(water_class + water_family, "lefse_water_type", width = 14, height = 8)
