#####################################
# 3. Alpha diversity
#####################################
# Samples are normalised to the smallest library size with scaling with
# ranked subsampling (SRS). Diversity (Chao1, Shannon, Simpson) is then
# compared with environmental variables (Spearman) and between seasons and
# sites (Kruskal-Wallis + Dunn's test with Holm correction).

source("scripts/02_load_dataset.R")

alpha_dataset <- clone(dataset)
min_lib_size <- min(colSums(dataset$otu_table))
alpha_dataset$rarefy_samples(method = "SRS", sample.size = min_lib_size)

alpha <- trans_alpha$new(dataset = alpha_dataset, group = "date")

chao_shan <- subset(alpha$data_alpha, Measure %in% c("Chao1", "Shannon"))
chao <- subset(chao_shan, Measure == "Chao1")
shannon <- subset(chao_shan, Measure == "Shannon")
simpson <- subset(alpha$data_alpha, Measure %in% c("Simpson"))
write_tsv(alpha$data_alpha, "results/alpha_diversity_values.tsv")

# --- Diversity vs environmental gradients (Figure 2 of the report) --------------------
cor_plot <- function(x, xlab, title, ylab = NULL) {
  ggplot(chao_shan, aes(x = .data[[x]], y = Value)) +
    geom_smooth() +
    facet_wrap("Measure", scales = "free") +
    stat_cor(method = "spearman", label.x.npc = 0, label.y.npc = 1) +
    ylab(ylab) +
    xlab(xlab) +
    labs(title = title) +
    theme_bw() +
    theme(axis.title.x = element_text(face = "bold", size = 12),
          axis.title.y = element_text(face = "bold", size = 12))
}
sal_chaoshan <- cor_plot("salinity", "Salinity (PSU)", "A)", "Diversity Index")
temp_shan <- cor_plot("temperature_degC", "Temperature \u00b0C", "B)")
silicate_shan <- cor_plot("silicate_uM", "Silicate (uM)", "C)", "Diversity Index")
nitrate_plus_shan <- cor_plot("nitrite_plus_nitrate_uM", "Nitrite plus nitrate (uM)", "D)")
nitrite_shan <- cor_plot("nitrite_uM", "Nitrite (uM)", "Nitrite")
phosphate_shan <- cor_plot("phosphate_uM", "Phosphate (uM)", "Phosphate")

shannon_plots <- sal_chaoshan + temp_shan + silicate_shan + nitrate_plus_shan
save_fig(shannon_plots, "alpha_vs_environment", width = 12, height = 8)
save_fig(nitrite_shan + phosphate_shan, "alpha_vs_nitrite_phosphate", width = 12, height = 4)

# Spearman correlations for every metric x variable
env_vars <- c("salinity", "temperature_degC", "silicate_uM", "nitrite_uM",
              "nitrite_plus_nitrate_uM", "phosphate_uM")
spearman <- map_dfr(list(Chao1 = chao, Shannon = shannon), function(d) {
  map_dfr(env_vars, function(v) {
    ct <- suppressWarnings(cor.test(d[[v]], d$Value, method = "spearman"))
    tibble(variable = v, rho = unname(ct$estimate), p_value = ct$p.value)
  })
}, .id = "measure")
write_tsv(spearman, "results/alpha_spearman.tsv")
print(spearman)

# Collinearity between environmental variables
model <- lm(Value ~ temperature_degC + salinity + silicate_uM, data = shannon)
save_stats(vif(model), "alpha_vif")

# --- Diversity by season (Figure 6 of the report) ----------------------------------------
chao_shan_box_season <- ggplot(chao_shan, aes(y = Value, fill = season, x = season)) +
  geom_boxplot() +
  facet_wrap("Measure", scales = "free") +
  xlab("Season") +
  ylab("Diversity Index") +
  scale_fill_manual(values = season_colours) +
  theme_bw() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1, size = 12),
        axis.title.x = element_text(face = "bold", size = 12),
        axis.title.y = element_text(face = "bold", size = 12),
        legend.position = "none")
save_fig(chao_shan_box_season, "alpha_by_season", width = 9, height = 6)

simpsons_box <- ggplot(simpson, aes(y = Value, fill = season, x = season)) +
  geom_boxplot() +
  xlab("Season") +
  ylab("Simpsons index") +
  scale_fill_manual(values = season_colours) +
  theme_bw() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1, face = "bold", size = 12, colour = "black"),
        axis.title.y = element_text(face = "bold", size = 12),
        axis.title.x = element_text(face = "bold", size = 12),
        legend.position = "none")
save_fig(simpsons_box, "simpson_by_season", width = 5, height = 5)

chao_shan_box_site <- ggplot(chao_shan, aes(y = Value, fill = Site, x = Site)) +
  geom_boxplot() +
  facet_wrap("Measure", scales = "free") +
  xlab("Site") +
  ylab("Diversity Index") +
  scale_fill_manual(values = c("Cobden-Bridge" = "dodgerblue", "Empress-Dock" = "indianred2",
                               "Itchen-Bridge" = "green3", "Nature-Reserve" = "darkgrey",
                               "Northam-Bridge" = "orange", "Woodmills" = "hotpink")) +
  theme_bw() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1),
        axis.title.x = element_text(face = "bold", size = 12),
        axis.title.y = element_text(face = "bold", size = 12),
        legend.position = "none")
save_fig(chao_shan_box_site, "alpha_by_site", width = 9, height = 6)

# --- Kruskal-Wallis + Dunn's test (Holm) ---------------------------------------------------
group_tests <- list(
  shannon_season = list(shannon, "season"),
  chao1_season = list(chao, "season"),
  shannon_site = list(shannon, "Site"),
  chao1_site = list(chao, "Site")
)
for (nm in names(group_tests)) {
  d <- group_tests[[nm]][[1]]
  f <- as.formula(paste("Value ~", group_tests[[nm]][[2]]))
  d[[group_tests[[nm]][[2]]]] <- factor(d[[group_tests[[nm]][[2]]]])
  save_stats(list(kruskal = kruskal.test(f, data = d), dunn = dunnTest(f, data = d, method = "holm")),
             paste0("alpha_kruskal_dunn_", nm))
}

# Wilcoxon tests between sampling dates (microeco)
alpha$cal_diff(method = "wilcox")
write_tsv(alpha$res_diff, "results/alpha_wilcox_by_date.tsv")
