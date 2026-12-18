# Microbial communities along the Itchen estuary salinity gradient

![R](https://img.shields.io/badge/R-%E2%89%A54.3-276DC3?logo=r)
![Bioconductor](https://img.shields.io/badge/Bioconductor-DADA2%20%7C%20DECIPHER-1a81c2)
![microeco](https://img.shields.io/badge/microeco-community%20ecology-2e8b57)
![Data](https://img.shields.io/badge/data-16S%20rRNA%20V3--V4%20Illumina-orange)

**An end-to-end 16S rRNA amplicon analysis in R, from raw Illumina reads to
ecological conclusions.** I processed paired-end sequencing data from 36
water samples taken along the River Itchen estuary (Southampton, UK) over
19 months, and showed how salinity and season shape the bacterial and
archaeal communities.

![Overview: community composition, diversity gradients and seasonal diversity](figures/readme/00_overview.png)

---

## Key findings

- **Salinity structures the community.** Freshwater and marine communities
  differed significantly (PERMANOVA R² = 0.25, p = 0.003). Marine sites were
  dominated by the oligotrophic SAR11 clade (Pelagibacteraceae), freshwater
  sites by Actinobacteria.
- **Diversity falls as salinity and temperature rise.** Shannon diversity was
  negatively correlated with salinity (Spearman ρ = −0.48, p = 0.003) and
  temperature (ρ = −0.70, p = 1.9 × 10⁻⁶).
- **Strong seasonal turnover.** Diversity was highest in winter and lowest in
  summer (Kruskal-Wallis χ² = 21.4, p = 2.2 × 10⁻⁵; median Shannon 5.65 vs
  4.36). Summer and winter communities were the most different (PERMANOVA
  R² = 0.43, p = 0.0015).
- **Season and salinity together explain half the variation.** In a joint
  PERMANOVA, season explained 29% and salinity 21% of community variation
  (both p = 0.001).
- **A winter sewage signal.** Gut-associated taxa (Clostridia,
  Lachnospiraceae, Prevotellaceae) rose in winter, consistent with higher
  rainfall washing sewage and runoff into the river.

## What this project demonstrates

| Area | Evidence in this repo |
|---|---|
| **NGS processing** | Quality filtering, primer trimming, error learning, denoising to ASVs, read merging and chimera removal with **DADA2**; reads tracked through every step |
| **Taxonomic classification** | **DECIPHER IdTaxa** against **SILVA SSU r138.2**; removal of chloroplast and mitochondrial reads |
| **Community ecology** | Alpha diversity (Chao1, Shannon, Simpson) after **SRS normalisation**; beta diversity (Bray-Curtis) with **NMDS, PCoA and PCA** |
| **Statistics** | **PERMANOVA**, dispersion tests (betadisper), Spearman correlations, Kruskal-Wallis + Dunn's tests, **variance inflation factors** for collinearity |
| **Biomarker discovery** | **LEfSe** and metagenomeSeq (metastat) to find taxa that differ between water types and seasons |
| **Data visualisation** | A dedicated script (`07_readme_figures.R`) that redraws every key result in one consistent ggplot2 style: ordinations, violin plots with pairwise test brackets, lollipop charts and correlation heatmaps |
| **Reproducible code** | Numbered R scripts that run top to bottom, one script per analysis stage, outputs written to `figures/` and `results/` |

## Study design

| | |
|---|---|
| **Sites** | 6, from the tidal limit (Woodmills) to the estuary mouth (Empress Dock) |
| **Sampling** | 6 dates, July 2024 to February 2026 (summer, autumn, winter) |
| **Samples** | 36 surface-water samples |
| **Sequencing** | 16S rRNA gene V3-V4 region (primers Pro341F / Pro805R), Illumina MiSeq i100 Plus, paired-end; 1.08 million read pairs, 440,000 high-quality merged reads after DADA2 |
| **Metadata** | Salinity, temperature, nitrite, nitrite + nitrate, phosphate, silicate |
| **Water types** | Freshwater (Woodmills, Cobden Bridge), brackish (Northam Bridge, Nature Reserve), marine (Itchen Bridge, Empress Dock) |

## Pipeline

```mermaid
flowchart LR
    A[Paired-end FASTQ] --> B[DADA2<br/>filter & trim, learn errors,<br/>denoise, merge, remove chimeras]
    B --> C[ASV table]
    B --> D[IdTaxa<br/>SILVA r138.2]
    C & D & M[Sample metadata] --> E[microeco dataset<br/>remove organelles]
    E --> F[Alpha diversity<br/>SRS, Chao1, Shannon]
    E --> G[Beta diversity<br/>Bray-Curtis, NMDS, PCoA,<br/>PERMANOVA]
    E --> H[Composition<br/>class & family]
    E --> I[LEfSe / metastat<br/>biomarker taxa]
    E --> J[Taxa vs environment<br/>Spearman]
```

## Results

### Communities follow the salinity gradient
![PCoA of Bray-Curtis dissimilarity coloured by salinity](figures/readme/01_pcoa_salinity.png)

### Diversity falls with salinity and temperature
![Shannon diversity against salinity and temperature](figures/readme/02_diversity_gradients.png)

Salinity and nitrate were collinear (variance inflation factors), so their
effects cannot be separated with these data.

### Diversity peaks in winter
![Chao1 and Shannon diversity by season with Dunn's test brackets](figures/readme/03_diversity_by_season.png)

| PERMANOVA (Bray-Curtis, 999 permutations) | F | R² | Adjusted p |
|---|---|---|---|
| Summer vs winter | 16.34 | 0.43 | 0.0015 |
| Winter vs autumn | 9.99 | 0.31 | 0.0015 |
| Autumn vs summer | 3.51 | 0.14 | 0.0040 |
| Marine vs freshwater | 7.22 | 0.25 | 0.003 |
| Brackish vs marine | 2.38 | 0.10 | 0.057 |
| Freshwater vs brackish | 2.05 | 0.09 | 0.057 |

### From river to sea
![Class-level composition at each site by season](figures/readme/04_composition_along_estuary.png)

### Indicator taxa
![LEfSe indicator families for water type and season](figures/readme/05_biomarker_families.png)

SAR11 (Clade I, Pelagibacteraceae) marks the marine sites and
Actinobacteria the freshwater sites. In winter, gut-associated families
(Lachnospiraceae, Ruminococcaceae, Prevotellaceae) rise, pointing to sewage
and runoff after heavier rainfall.

### Which taxa track the environment?
<p align="center"><img src="figures/readme/06_family_environment_heatmap.png" width="65%"></p>

## Repository structure

```
itchen-estuary-16s/
├── run_all.R                        # runs every step in order
├── scripts/
│   ├── 00_install_packages.R        # one-off package installation
│   ├── 01_dada2_taxonomy.R          # FASTQ -> ASV table + taxonomy
│   ├── 02_load_dataset.R            # builds the microeco dataset (used by 03-06)
│   ├── 03_alpha_diversity.R         # SRS, Chao1/Shannon/Simpson, correlations, Kruskal-Wallis
│   ├── 04_beta_diversity.R          # Bray-Curtis, NMDS/PCoA/PCA, PERMANOVA, betadisper
│   ├── 05_community_composition.R   # composition plots, LEfSe, metastat
│   ├── 06_environment.R             # taxa vs environment, nutrients vs salinity
│   └── 07_readme_figures.R          # polished figures used in this README
├── figures/                         # figures (created by the scripts)
│   └── readme/                      # README figures (created by script 07)
├── results/                         # statistical outputs (created by the scripts)
└── data/README.md                   # input files and their format
```

## How to run

1. Install the packages (once):
   ```r
   source("scripts/00_install_packages.R")
   ```
2. Add the inputs described in [data/README.md](data/README.md): the FASTQ
   files, `metadata.csv` and the SILVA classifier.
3. Open the project folder in RStudio and run:
   ```r
   source("run_all.R")
   ```

To redraw only the README figures (after script 01 has run):
```r
source("scripts/07_readme_figures.R")
```

Figures are written to `figures/` and statistics (PERMANOVA tables,
correlations, LEfSe results, read tracking) to `results/`.

## Limitations and next steps

I am aware of the following limitations, and they are the next things I
would improve:

- **Repeated sampling.** Each site was sampled six times, so samples are
  not fully independent. Mixed models with site as a random effect, and
  PERMANOVA with permutations restricted within site, would account for
  this.
- **Multiple testing.** The correlations are reported without correction
  across tests; a Benjamini-Hochberg adjustment would be more conservative.
- **Differential abundance.** LEfSe is prone to false positives on
  compositional data; confirming results with ANCOM-BC2 or ALDEx2 would
  make them more robust.
- **Design.** One sample per site and date (no replicates), no spring
  samples, and no blank or mock-community controls.

## Acknowledgements

Samples were collected by the University of Southampton for the module
SOES3031 (Marine Microbial Ecology and Biotechnology); laboratory methods
followed the module practical protocol. The bioinformatic and statistical
analysis is my own. Sequencing data belong to the University of
Southampton and are not included in this repository.

## Author

**Ashton Moles** · [GitHub](https://github.com/Ashton-moles)
