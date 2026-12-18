#####################################
# 4. Beta diversity
#####################################
# Bray-Curtis dissimilarity, ordinated with NMDS, PCoA and PCA, and tested
# with PERMANOVA (overall and pairwise) and dispersion tests (betadisper).

source("scripts/02_load_dataset.R")

dataset$cal_abund()
dataset$cal_betadiv(method = "bray")

beta_dataset <- trans_beta$new(dataset = dataset, group = "date", measure = "bray")

ord_plot <- function(colour, colours, title, legend = TRUE) {
  p <- beta_dataset$plot_ordination(
    plot_color = colour, plot_shape = colour, plot_type = c("point", "ellipse"),
    color_values = colours, shape_values = c(15, 16, 17, 18, 19, 20)
  ) +
    theme_bw() +
    geom_text_repel(aes(label = salinity), show.legend = FALSE) +
    labs(title = title)
  if (legend) {
    p + theme(legend.text = element_text(face = "bold", size = 14),
              legend.title = element_text(face = "bold", size = 14))
  } else {
    p + theme(legend.position = "none")
  }
}
water_colours <- c("green4", "orange", "purple")
season_cols <- unname(season_colours)

# --- NMDS (Figure 3A / 7A) -----------------------------------------------------------
beta_dataset$cal_ordination(method = "NMDS")
bray_site <- ord_plot("water_type", water_colours, "A)", legend = FALSE)
bray_season <- ord_plot("season", season_cols, "A)", legend = FALSE)

# Stress of the NMDS solution
nmds_model <- beta_dataset$res_ordination$model
save_stats(paste("NMDS stress:", round(nmds_model$stress, 3)), "nmds_stress")
png("figures/nmds_stressplot.png", width = 1600, height = 1600, res = 300)
vegan::stressplot(nmds_model)
dev.off()

# --- PCoA (Figure 3B / 7B) -------------------------------------------------------------
beta_dataset$cal_ordination(method = "PCoA")
PCoa_site <- ord_plot("water_type", water_colours, "B)")
PCoA_season <- ord_plot("season", season_cols, "B)")

water_type_comb <- bray_site + PCoa_site
season_comb <- bray_season + PCoA_season
save_fig(water_type_comb, "beta_water_type", width = 12, height = 5.5)
save_fig(season_comb, "beta_season", width = 12, height = 5.5)

# --- PCA ------------------------------------------------------------------------------------
beta_dataset$cal_ordination(method = "PCA")
site_colours <- c("dodgerblue", "indianred2", "green3", "black", "orange", "hotpink")
PCA_site <- ord_plot("Site", site_colours, "A)")
PCA_season <- ord_plot("season", season_cols, "B)")
save_fig(PCA_site + PCA_season, "pca_site_season", width = 13, height = 5.5)

# --- Dispersion and PERMANOVA ------------------------------------------------------------------
beta_dataset$cal_betadisper()
save_stats(beta_dataset$res_betadisper, "betadisper_date")

beta_dataset$cal_manova(manova_set = "season + salinity", by = "margin")
save_stats(beta_dataset$res_manova, "permanova_season_salinity")

beta_dataset$cal_manova(group = "season", manova_all = FALSE)     # Table 3 of the report
save_stats(beta_dataset$res_manova, "permanova_pairwise_season")

beta_dataset$cal_manova(group = "water_type", manova_all = FALSE) # Table 1 of the report
save_stats(beta_dataset$res_manova, "permanova_pairwise_water_type")

# Does salinity differ between seasons?
save_stats(kruskal.test(salinity ~ season, data = mdata), "salinity_by_season_kruskal")
salinity_by_date <- ggplot(mdata, aes(y = salinity, x = date, fill = date)) +
  geom_boxplot() +
  theme_bw() +
  theme(legend.position = "none")
save_fig(salinity_by_date, "salinity_by_date", width = 7, height = 5)
