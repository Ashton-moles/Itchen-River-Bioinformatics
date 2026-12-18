#####################################
# 1. Raw reads -> ASV table + taxonomy (DADA2 + DECIPHER IdTaxa)
#####################################
# Input:  metadata.csv (columns sample, fwd_path, rev_path, ...)
#         classifiers/SILVA_SSU_r138_2_2024.RData
# Output: ASV_count_table.tsv, ASV_taxonomy_table.tsv, rep-seqs.fasta,
#         results/read_tracking.tsv, figures/quality_profiles.png

library(tidyverse)
library(dada2)
library(DECIPHER)

dir.create("results", showWarnings = FALSE)
dir.create("figures", showWarnings = FALSE)

mdata <- read.csv("metadata.csv")

# Quality profiles, used to choose the truncation lengths below
ggsave("figures/quality_profiles.png",
       plotQualityProfile(c(mdata$fwd_path[1], mdata$rev_path[1])),
       width = 10, height = 5)

# --- Quality filtering ---------------------------------------------------------
# trimLeft removes the primers (Pro341F = 17 bp, Pro805R = 21 bp);
# truncLen cuts reads where quality drops.
filt_dir <- file.path("filtered_reads")
if (!file_test("-d", filt_dir)) dir.create(filt_dir)
mdata <- mdata %>%
  mutate(
    filtF = file.path(filt_dir, paste0(sample, "_R1_filt.fastq.gz")),
    filtR = file.path(filt_dir, paste0(sample, "_R2_filt.fastq.gz"))
  )
out <- filterAndTrim(mdata$fwd_path, mdata$filtF,
                     mdata$rev_path, mdata$filtR,
                     truncLen = c(260, 230), trimLeft = c(17, 21),
                     maxN = 0, maxEE = c(2, 2), truncQ = 2,
                     rm.phix = TRUE, compress = TRUE,
                     multithread = FALSE)

# --- Error models, denoising, merging, chimera removal ------------------------------
errorF <- learnErrors(mdata$filtF, verbose = TRUE, multithread = FALSE)
errorR <- learnErrors(mdata$filtR, verbose = TRUE, multithread = FALSE)
ggsave("figures/error_model_forward.png", plotErrors(errorF, nominalQ = TRUE), width = 8, height = 7)

dadaF <- dada(mdata$filtF, err = errorF, multithread = FALSE)
dadaR <- dada(mdata$filtR, err = errorR, multithread = FALSE)
merged <- mergePairs(dadaF, mdata$filtF, dadaR, mdata$filtR,
                     verbose = TRUE, trimOverhang = TRUE, minOverlap = 12)
seqtab <- makeSequenceTable(merged)
rownames(seqtab) <- mdata$sample

seqtab.nochim <- removeBimeraDenovo(seqtab, method = "consensus",
                                    multithread = FALSE, verbose = TRUE)

# Reads kept at every step, per sample
count_reads <- function(x) sum(getUniques(x))
seq.counts <- data.frame(
  sample = mdata$sample,
  input = out[, 1], filtered = out[, 2],
  denoisedF = sapply(dadaF, count_reads),
  denoisedR = sapply(dadaR, count_reads),
  merged = sapply(merged, count_reads),
  non_chimeric = rowSums(seqtab.nochim)
) %>%
  mutate(percent_retained = round(100 * non_chimeric / input, 1))
write_tsv(seq.counts, "results/read_tracking.tsv")

# --- Taxonomy with IdTaxa (SILVA SSU r138.2) ---------------------------------------
dna <- DNAStringSet(getSequences(seqtab.nochim))
load("classifiers/SILVA_SSU_r138_2_2024.RData")   # creates `trainingSet`
ids <- IdTaxa(dna, trainingSet, strand = "both", processors = NULL, threshold = 50)

ranks <- c("domain", "phylum", "class", "order", "family", "genus", "species")
taxid <- t(sapply(ids, function(x) {
  m <- match(ranks, x$rank)
  x$taxon[m]
}))
colnames(taxid) <- ranks

# --- Write outputs with short ASV names ----------------------------------------------
asv_names <- paste0("ASV", seq_along(dna))
names(dna) <- asv_names
writeXStringSet(dna, "rep-seqs.fasta")

colnames(seqtab.nochim) <- asv_names
asv_table <- as.data.frame(t(seqtab.nochim)) %>% rownames_to_column("ASV_ID")
write_tsv(asv_table, "ASV_count_table.tsv")

rownames(taxid) <- asv_names
asv_taxonomy <- as.data.frame(taxid) %>% rownames_to_column("ASV_ID")
write_tsv(asv_taxonomy, "ASV_taxonomy_table.tsv")
