#####################################
# 7. Polished figures for the GitHub README
#####################################
# Re-draws the main results of scripts 03-06 in one consistent, clean style
# and saves them to figures/readme/. Run after script 01 has produced the
# ASV and taxonomy tables:
#   source("scripts/07_readme_figures.R")

source("scripts/02_load_dataset.R")
library(vegan)
library(scales)

out_dir <- "figures/readme"
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
set.seed(2026)

# =====================================================================
# Style: one palette and theme for every figure
# =====================================================================
pal_season <- c(summer = "#E76F51", autumn = "#E9A23B", winter = "#2A9D8F")
pal_water <- c(freshwater = "#6A994E", brackish = "#D4A373", marine = "#1D3557")
site_order <- c("Woodmills", "Cobden-Bridge", "Northam-Bridge", "Nature-Reserve",
                "Itchen-Bridge", "Empress-Dock")

theme_readme <- function(base_size = 13) {
  theme_minimal(base_size = base_size) +
    theme(
      plot.title = element_text(face = "bold", size = rel(1.25), margin = margin(b = 4)),
      plot.subtitle = element_text(colour = "grey35", margin = margin(b = 10)),
      plot.caption = element_text(colour = "grey50", size = rel(0.75), hjust = 0),
      plot.title.position = "plot",
      plot.caption.position = "plot",
      axis.title = element_text(face = "bold", colour = "grey20"),
      axis.text = element_text(colour = "grey30"),
      panel.grid.minor = element_blank(),
      panel.grid.major = element_line(colour = "grey92"),
      strip.text = element_text(face = "bold", size = rel(1), hjust = 0),
      legend.title = element_text(face = "bold"),
      legend.position = "bottom",
      plot.background = element_rect(fill = "white", colour = NA),
      plot.margin = margin(15, 15, 15, 15)
    )
}

save_readme <- function(plot, name, width, height) {
  ggsave(file.path(out_dir, paste0(name, ".png")), plot,
         width = width, height = height, dpi = 300, bg = "white")
}

fmt_p <- function(p) {
  ifelse(p < 0.001, "p < 0.001", paste0("p = ", formatC(p, format = "f", digits = 3)))
}

# Last named rank from a "d__...|p__...|f__Name" string, without prefix
taxon_label <- function(x) {
  last <- sub(".*\\|", "", x)
  gsub("^[a-z]__", "", last)
}

meta <- dataset$sample_table
meta$Site <- factor(meta$Site, levels = intersect(site_order, unique(meta$Site)))
meta$season <- factor(meta$season, levels = c("summer", "autumn", "winter"))

# =====================================================================
# Data shared by several figures
# =====================================================================
# Alpha diversity on SRS-normalised counts (as in script 03)
alpha_dataset <- clone(dataset)
alpha_dataset$rarefy_samples(method = "SRS", sample.size = min(colSums(dataset$otu_table)))
alpha <- trans_alpha$new(dataset = alpha_dataset, group = "season")
alpha_df <- alpha$data_alpha %>%
  filter(Measure %in% c("Chao1", "Shannon")) %>%
  mutate(season = factor(season, levels = c("summer", "autumn", "winter")))

# Bray-Curtis on relative abundances
rel_abund <- t(apply(dataset$otu_table, 2, function(x) x / sum(x)))
bray <- vegdist(rel_abund, method = "bray")

# =====================================================================
# Figure 1 (hero): PCoA coloured by salinity
# =====================================================================
pcoa <- cmdscale(bray, k = 2, eig = TRUE)
var_expl <- round(100 * pcoa$eig[1:2] / sum(pcoa$eig[pcoa$eig > 0]), 1)
pcoa_df <- data.frame(PC1 = pcoa$points[, 1], PC2 = pcoa$points[, 2], sample = rownames(pcoa$points)) %>%
  left_join(meta %>% rownames_to_column("sample"), by = "sample")

perm_water <- adonis2(bray ~ water_type, data = meta[labels(bray), ], permutations = 999)
perm_season <- adonis2(bray ~ season, data = meta[labels(bray), ], permutations = 999)

hero <- ggplot(pcoa_df, aes(PC1, PC2)) +
  stat_ellipse(aes(group = water_type, colour = water_type), type = "t", level = 0.95,
               linewidth = 0.8, linetype = "dashed", show.legend = FALSE) +
  geom_point(aes(fill = salinity, shape = season), size = 4, colour = "white", stroke = 0.6) +
  annotate("text", x = Inf, y = Inf, hjust = 1.05, vjust = 1.5, size = 3.8, colour = "grey25",
           label = sprintf("PERMANOVA\nwater type: R\u00b2 = %.2f, %s\nseason: R\u00b2 = %.2f, %s",
                           perm_water$R2[1], fmt_p(perm_water$`Pr(>F)`[1]),
                           perm_season$R2[1], fmt_p(perm_season$`Pr(>F)`[1]))) +
  scale_fill_viridis_c(option = "mako", direction = -1, end = 0.9, name = "Salinity (PSU)",
                       guide = guide_colourbar(barwidth = unit(5, "cm"), title.vjust = 0.8)) +
  scale_colour_manual(values = pal_water) +
  scale_shape_manual(values = c(summer = 21, autumn = 22, winter = 24), name = "Season") +
  labs(
    title = "Salinity and season shape the Itchen estuary microbiome",
    subtitle = "PCoA of Bray-Curtis dissimilarity; dashed ellipses show freshwater, brackish and marine sites",
    x = paste0("PCoA 1 (", var_expl[1], "%)"),
    y = paste0("PCoA 2 (", var_expl[2], "%)"),
    caption = "36 samples, 6 sites x 6 dates (Jul 2024 - Feb 2026). 16S rRNA V3-V4, Illumina MiSeq."
  ) +
  theme_readme() +
  guides(shape = guide_legend(override.aes = list(fill = "grey40", size = 4)))
save_readme(hero, "01_pcoa_salinity", width = 9.5, height = 7.5)

# =====================================================================
# Figure 2: diversity along salinity and temperature
# =====================================================================
grad_df <- alpha_df %>%
  filter(Measure == "Shannon") %>%
  select(Sample, Value, season, salinity, temperature_degC) %>%
  pivot_longer(c(salinity, temperature_degC), names_to = "variable", values_to = "x") %>%
  mutate(variable = dplyr::recode(variable, salinity = "Salinity (PSU)", temperature_degC = "Temperature (\u00b0C)"))
grad_lab <- grad_df %>%
  group_by(variable) %>%
  summarise(
    rho = suppressWarnings(cor.test(x, Value, method = "spearman"))$estimate,
    p = suppressWarnings(cor.test(x, Value, method = "spearman"))$p.value
  ) %>%
  mutate(label = sprintf("Spearman \u03c1 = %.2f\n%s", rho, fmt_p(p)))

gradients <- ggplot(grad_df, aes(x, Value)) +
  geom_smooth(method = "loess", formula = y ~ x, colour = "grey20", fill = "grey85", linewidth = 0.9) +
  geom_point(aes(fill = season), shape = 21, size = 3.3, colour = "white", stroke = 0.5) +
  geom_text(data = grad_lab, aes(x = -Inf, y = -Inf, label = label), hjust = -0.1, vjust = -0.4,
            size = 3.6, colour = "grey20", lineheight = 0.95) +
  facet_wrap(~variable, scales = "free_x", strip.position = "bottom") +
  scale_fill_manual(values = pal_season, name = "Season") +
  labs(title = "Diversity falls as the water gets saltier and warmer",
       subtitle = "Shannon diversity of each sample (SRS-normalised)",
       x = NULL, y = "Shannon diversity (H')") +
  theme_readme() +
  theme(strip.placement = "outside", strip.text = element_text(hjust = 0.5, size = 12))
save_readme(gradients, "02_diversity_gradients", width = 10, height = 5.5)

# =====================================================================
# Figure 3: diversity by season with pairwise tests
# =====================================================================
dunn_brackets <- alpha_df %>%
  group_by(Measure) %>%
  group_modify(function(d, key) {
    res <- dunnTest(Value ~ season, data = d, method = "holm")$res
    pairs <- strsplit(res$Comparison, " - ")
    tibble(group1 = sapply(pairs, `[`, 1), group2 = sapply(pairs, `[`, 2), p.adj = res$P.adj)
  }) %>%
  mutate(label = case_when(p.adj < 0.001 ~ "***", p.adj < 0.01 ~ "**", p.adj < 0.05 ~ "*", TRUE ~ "ns")) %>%
  left_join(alpha_df %>% group_by(Measure) %>% summarise(top = max(Value), span = diff(range(Value))),
            by = "Measure") %>%
  group_by(Measure) %>%
  mutate(y.position = top + span * (0.08 + 0.11 * (row_number() - 1))) %>%
  ungroup()

kw <- alpha_df %>%
  group_by(Measure) %>%
  summarise(p = kruskal.test(Value ~ season)$p.value) %>%
  mutate(strip = sprintf("%s\nKruskal-Wallis %s", Measure, fmt_p(p)))
strip_lab <- setNames(kw$strip, kw$Measure)

season_box <- ggplot(alpha_df, aes(season, Value)) +
  geom_violin(aes(fill = season), colour = NA, alpha = 0.25, width = 0.9) +
  geom_boxplot(aes(colour = season), width = 0.22, outlier.shape = NA, linewidth = 0.7, fill = "white") +
  geom_jitter(aes(fill = season), shape = 21, colour = "white", size = 2.4, width = 0.08, stroke = 0.4) +
  stat_pvalue_manual(dunn_brackets, label = "label", tip.length = 0.01, size = 4.2, bracket.size = 0.4) +
  facet_wrap(~Measure, scales = "free_y", labeller = as_labeller(strip_lab)) +
  scale_fill_manual(values = pal_season) +
  scale_colour_manual(values = pal_season) +
  scale_y_continuous(expand = expansion(mult = c(0.05, 0.1))) +
  labs(title = "Microbial diversity peaks in winter",
       subtitle = "Dunn's post hoc test, Holm-adjusted: * p < 0.05, ** p < 0.01, *** p < 0.001",
       x = NULL, y = NULL) +
  theme_readme() +
  theme(legend.position = "none", axis.text.x = element_text(size = 12, face = "bold"))
save_readme(season_box, "03_diversity_by_season", width = 10, height = 6)

# =====================================================================
# Figure 4: community composition from river to sea
# =====================================================================
cls <- rowsum(as.matrix(dataset$otu_table), group = gsub("^c__", "", dataset$tax_table$class))
rownames(cls)[rownames(cls) == ""] <- "Unclassified"
cls_rel <- sweep(cls, 2, colSums(cls), "/")
top_cls <- names(sort(rowMeans(cls_rel), decreasing = TRUE))
top_cls <- head(setdiff(top_cls, "Unclassified"), 10)

comp_df <- as.data.frame(t(cls_rel)) %>%
  rownames_to_column("sample") %>%
  pivot_longer(-sample, names_to = "class", values_to = "abundance") %>%
  mutate(class = ifelse(class %in% top_cls, class, "Other")) %>%
  left_join(meta %>% rownames_to_column("sample"), by = "sample") %>%
  group_by(Site, season, class) %>%
  summarise(abundance = sum(abundance) / n_distinct(sample), .groups = "drop") %>%
  mutate(class = factor(class, levels = c(top_cls, "Other")))

pal_class <- c(c("#264653", "#2A9D8F", "#8AB17D", "#E9C46A", "#F4A261", "#E76F51",
                 "#9B5DE5", "#B56576", "#3A86FF", "#5C4D3C")[seq_along(top_cls)], "grey82")
names(pal_class) <- c(top_cls, "Other")

composition <- ggplot(comp_df, aes(Site, abundance, fill = class)) +
  geom_col(width = 0.85, colour = "white", linewidth = 0.2) +
  facet_wrap(~season, nrow = 1) +
  scale_fill_manual(values = pal_class, name = NULL) +
  scale_y_continuous(labels = percent, expand = c(0, 0)) +
  scale_x_discrete(labels = function(x) gsub("-", " ", x)) +
  labs(title = "From river to sea: the dominant classes shift along the estuary",
       subtitle = "Mean relative abundance per site; sites ordered from the tidal limit (left) to the estuary mouth (right)",
       x = NULL, y = "Relative abundance") +
  theme_readme() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1, size = 10),
        panel.grid.major.x = element_blank(),
        legend.position = "right")
save_readme(composition, "04_composition_along_estuary", width = 13, height = 6.5)

# =====================================================================
# Figure 5: biomarker taxa (LEfSe) for water type and season
# =====================================================================
lefse_lollipop <- function(group, levels_pal, title, n_per_group = 6) {
  lefse <- trans_diff$new(dataset = dataset, method = "lefse", group = group,
                          alpha = 0.01, lefse_subgroup = NULL, taxa_level = "family")
  df <- lefse$res_diff %>%
    mutate(taxon = taxon_label(Taxa)) %>%
    filter(!grepl("uncl|^$", taxon)) %>%
    group_by(Group) %>%
    slice_max(LDA, n = n_per_group, with_ties = FALSE) %>%
    ungroup() %>%
    mutate(Group = factor(Group, levels = names(levels_pal))) %>%
    arrange(Group, LDA) %>%
    mutate(taxon = factor(taxon, levels = unique(taxon)))
  ggplot(df, aes(LDA, taxon, colour = Group)) +
    geom_segment(aes(x = 2, xend = LDA, yend = taxon), linewidth = 1.1, alpha = 0.6) +
    geom_point(size = 3.8) +
    scale_colour_manual(values = levels_pal, name = NULL, drop = TRUE) +
    scale_x_continuous(limits = c(2, NA), expand = expansion(mult = c(0, 0.05))) +
    labs(title = title, x = "LDA score (log10)", y = NULL) +
    theme_readme(base_size = 12) +
    theme(axis.text.y = element_text(face = "italic"), panel.grid.major.y = element_blank())
}
lefse_water <- lefse_lollipop("water_type", pal_water, "Water type")
lefse_season <- lefse_lollipop("season", pal_season, "Season")
biomarkers <- (lefse_water | lefse_season) +
  plot_annotation(
    title = "Indicator families for each water type and season",
    subtitle = "LEfSe (LDA effect size), top families per group, alpha = 0.01",
    theme = theme_readme()
  )
save_readme(biomarkers, "05_biomarker_families", width = 13, height = 7)

# =====================================================================
# Figure 6: taxa vs environment heatmap
# =====================================================================
env_cols <- c("salinity", "temperature_degC", "nitrite_uM", "nitrite_plus_nitrate_uM",
              "phosphate_uM", "silicate_uM")
env_labels <- c(salinity = "Salinity", temperature_degC = "Temperature", nitrite_uM = "Nitrite",
                nitrite_plus_nitrate_uM = "Nitrite + nitrate", phosphate_uM = "Phosphate",
                silicate_uM = "Silicate")
dataset$cal_abund()
env_dataset <- trans_env$new(dataset = dataset, env_cols = env_cols)
env_dataset$cal_cor(use_data = "family", cor_method = "spearman", use_taxa_num = 20)
cor_df <- env_dataset$res_cor %>%
  mutate(taxon = taxon_label(Taxa), Env = factor(env_labels[as.character(Env)], levels = env_labels)) %>%
  filter(taxon != "")
taxon_order <- cor_df %>%
  filter(Env == "Salinity") %>%
  arrange(Correlation) %>%
  pull(taxon)
cor_df$taxon <- factor(cor_df$taxon, levels = unique(taxon_order))

env_heat <- ggplot(cor_df, aes(Env, taxon, fill = Correlation)) +
  geom_tile(colour = "white", linewidth = 0.8) +
  geom_text(aes(label = Significance), colour = "grey15", size = 4.5, vjust = 0.75) +
  scale_fill_gradient2(low = "#2166AC", mid = "white", high = "#B2182B", limits = c(-1, 1),
                       name = "Spearman \u03c1", guide = guide_colourbar(barwidth = unit(5, "cm"))) +
  labs(title = "Which families track the environment?",
       subtitle = "20 most abundant families, ordered by their correlation with salinity\n* p < 0.05, ** p < 0.01, *** p < 0.001 (adjusted)",
       x = NULL, y = NULL) +
  theme_readme(base_size = 12) +
  theme(axis.text.x = element_text(angle = 35, hjust = 1, face = "bold"),
        axis.text.y = element_text(face = "italic"),
        panel.grid = element_blank())
save_readme(env_heat, "06_family_environment_heatmap", width = 8.5, height = 9)

# =====================================================================
# Overview panel for the top of the README
# =====================================================================
overview <- (hero + theme(legend.position = "right", plot.caption = element_blank()) |
               (gradients / season_box)) +
  plot_layout(widths = c(1.15, 1)) +
  plot_annotation(tag_levels = "A") 
save_readme(overview, "00_overview", width = 20, height = 11)

message("README figures saved to ", out_dir)
