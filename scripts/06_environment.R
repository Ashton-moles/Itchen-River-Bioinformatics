#####################################
# 6. Taxa vs environmental variables
#####################################
# Spearman correlations between the 25 most abundant classes/families and
# the measured environmental variables, plus how nutrients change along
# the salinity gradient.

source("scripts/02_load_dataset.R")

dataset$cal_abund()
env_cols <- c("salinity", "temperature_degC", "nitrite_uM", "nitrite_plus_nitrate_uM",
              "phosphate_uM", "silicate_uM")

env_dataset <- trans_env$new(dataset = dataset, env_cols = env_cols)

env_dataset$cal_cor(use_data = "class", cor_method = "spearman", use_taxa_num = 25)
write_tsv(env_dataset$res_cor, "results/class_environment_spearman.tsv")
class_corr_plot <- env_dataset$plot_cor() + ggtitle("A)") +
  theme(legend.position = "none", axis.text.x = element_text(face = "bold", size = 14))

env_dataset$cal_cor(use_data = "family", cor_method = "spearman", use_taxa_num = 25)
write_tsv(env_dataset$res_cor, "results/family_environment_spearman.tsv")
family_corr_plot <- env_dataset$plot_cor() + ggtitle("B)") +
  theme(legend.position = "none", axis.text.x = element_text(face = "bold", size = 14))

save_fig(class_corr_plot + family_corr_plot, "taxa_environment_correlations", width = 16, height = 9)

# --- Salinity and nutrients along the estuary -----------------------------------------------------
site_salinity <- mdata %>%
  mutate(Site = fct_reorder(Site, salinity, .fun = median)) %>%
  ggplot(aes(x = Site, y = salinity, fill = Site)) +
  geom_boxplot() +
  xlab("") +
  ylab("Salinity (PSU)") +
  theme_bw() +
  theme(legend.position = "none", axis.text.x = element_text(angle = 45, hjust = 1))
save_fig(site_salinity, "salinity_by_site", width = 7, height = 5)

save_stats(list(kruskal = kruskal.test(salinity ~ Site, data = mdata),
                dunn = dunnTest(salinity ~ factor(Site), data = mdata, method = "holm")),
           "salinity_by_site_kruskal_dunn")

nutrient_plots <- map(c("phosphate_uM", "nitrite_uM", "nitrite_plus_nitrate_uM", "silicate_uM"), function(v) {
  ggplot(mdata, aes(x = salinity, y = .data[[v]])) +
    geom_point() +
    geom_smooth(method = "lm", formula = y ~ x) +
    xlab("Salinity (PSU)") +
    theme_bw()
})
save_fig(wrap_plots(nutrient_plots, ncol = 2), "nutrients_vs_salinity", width = 9, height = 7)

save_stats(list(
  salinity_vs_nitrate = cor.test(mdata$salinity, mdata$nitrite_plus_nitrate_uM),
  silicate_vs_nitrate = cor.test(mdata$silicate_uM, mdata$nitrite_plus_nitrate_uM)
), "nutrient_correlations")
