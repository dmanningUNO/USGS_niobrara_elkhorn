setwd("/home/kellar/bincysunny/Thesis")
BiocManager::install("dada2")
BiocManager::install("phyloseq")

datatributary <- paste("/home/kellar/bincysunny/Thesis", sep='')
list.files(datatributary)
dataFtri <- sort(list.files(datatributary, pattern="_R1_001.fastq.gz", full.names = TRUE))
dataRtri <- sort(list.files(datatributary, pattern="_R2_001.fastq.gz", full.names = TRUE))

# Extract sample names, assuming filenames have format: SAMPLENAME_XXX.fastq
list.sample.names <- sapply(strsplit(basename(dataFtri), "_"), `[`, 1)
list.sample.names
list.sample.names <- sapply(strsplit(basename(dataRtri), "_"), `[`, 1)
list.sample.names
library("tidyverse")
library("gridExtra")
library("Rcpp")
library("dada2")
library("dplyr")
library("phyloseq")

plotQualityProfile(dataFtri[1:3])
plotQualityProfile(dataRtri[1:3])

# Place filtered files in filtered/ subdirectory
filt.dataFtri <- file.path(datatributary, "filtered", paste0(list.sample.names, "_F_filt.fastq.gz"))
filt.dataRtri <- file.path(datatributary, "filtered", paste0(list.sample.names, "_R_filt.fastq.gz"))
names(filt.dataFtri) <- list.sample.names
names(filt.dataRtri) <- list.sample.names
outputRitri <- filterAndTrim(dataFtri, filt.dataFtri, dataRtri, filt.dataRtri, truncLen=c(290,220),
                             maxN=0, maxEE=c(2,2), truncQ=2, rm.phix=TRUE,
                             compress=TRUE, multithread=FALSE) # On Windows set multithread=FALSE
head(outputRitri)
outputRitri
write.csv(outputRitri, "outputRitri.csv")
head(outputRitri)


#error rates for forward reads
errForward <- learnErrors(filt.dataFtri, multithread=TRUE)
#error rates for reverse reads
errReverse <- learnErrors(filt.dataRtri, multithread=TRUE)
# To estimate the error rates for forward reads
plotErrors(errForward, nominalQ=TRUE)
# To estimate the error rates for reverse reads
plotErrors(errReverse, nominalQ=TRUE)
#Apply core sample sequence algorithm on trimmed forward and reverse reads
dadaFtri <- dada(filt.dataFtri, err=errForward, multithread=TRUE)
dadaRtri <- dada(filt.dataRtri, err=errReverse, multithread=TRUE)
dadaFtri[[1]]

# To merge forward and reverse reads
#merges forward and reverse reads that have been processed by the DADA2 algorithm. The merging step aligns the paired reads, ensuring they overlap correctly to form a single high-quality read
merge.reads <- mergePairs(dadaFtri, filt.dataFtri, dadaRtri, filt.dataRtri, verbose=TRUE)
head(merge.reads[[1]])
#constructs an (ASV) table, where rows represent samples and columns represent unique sequences
seqtab <- makeSequenceTable(merge.reads)
#displays the dimensions of the sequence table, indicating the number of samples and the number of unique sequences
dim(seqtab)
sum(seqtab)
#calculates and displays the distribution of sequence lengths in the sequence table, which helps in identifying any unusual sequences
table(nchar(getSequences(seqtab)))
####
seqtab.filtered <- seqtab[, nchar(colnames(seqtab)) >= 405 & nchar(colnames(seqtab)) <= 420]
dim(seqtab.filtered)
sum(seqtab.filtered)



#Removing Chimeric Sequences
seqtab.nochim <- removeBimeraDenovo(seqtab.filtered, method="consensus", multithread=TRUE, verbose=TRUE)

dim(seqtab.nochim)
sum(seqtab.nochim)/sum(seqtab)

#tracks the number of reads retained at each step of the DADA2 pipeline, from initial filtering to chimera removal
getN <- function(x) sum(getUniques(x))
track.nbr.reads <- cbind(outputRitri, sapply(dadaFtri, getN), sapply(dadaRtri, getN), sapply(merge.reads, getN), rowSums(seqtab.nochim))

colnames(track.nbr.reads) <- c("input", "filtered", "denoisedF", "denoisedR", "merged", "nonchim")
rownames(track.nbr.reads) <- list.sample.names


#download silva database
silva <- "silva_nr_v138_train_set.fa.gz" # don't change this
#Assign taxonomy
taxa <- assignTaxonomy(seqtab.nochim, silva, multithread=TRUE, verbose=TRUE)
taxa.print <- taxa # Removing sequence rownames for display only
rownames(taxa.print) <- NULL
head(taxa.print)

sequence_outfile <- "dada2_nochim.fa"
print(paste0('Writing FASTA file ', sequence_outfile, ' with ', ncol(seqtab.nochim), ' sequences.'))

file.remove(sequence_outfile) # Make sure the file does not exist
if (file.exists(sequence_outfile)) {
  file.remove(sequence_outfile)
}

for (i in 1:ncol(seqtab.nochim)){
  cat(paste0(">ASV_", i), file = sequence_outfile, sep="\n", append = TRUE)
  cat(colnames(seqtab.nochim)[i], file = sequence_outfile, sep="\n", append= TRUE)
}

##INTRODUCE METADATA

metadata_df = read.csv("metadataRiTri.csv", row.names=1)

metadata_df

colnames(seqtab.nochim) <- paste0("ASV_", seq(1:ncol(seqtab.nochim)))
rownames(taxa) <- paste0("ASV_", seq(1:nrow(taxa)))

seqtab.nochim[1:3,1:3]

taxa[1:3,] 

metadata_df[1:3,] 

seqtab.nochim.0 <- seqtab.nochim
taxa.0 <- taxa
metadata_df.0 <- metadata_df


ASV <- otu_table(seqtab.nochim, taxa_are_rows = FALSE)
write.csv(ASV,"ASVRitri.csv")
ASVt <-t(ASV)
write.csv(ASVt,"ASVRitrit.csv")

md <- sample_data(metadata_df.0)

tax_tab <- tax_table(taxa)
write.csv(tax_tab,"taxaRitri1.csv")
sample_names(ASV) <-str_split(sample_names(ASV), pattern = "_", simplify = T)[,1]

sample_names(md)

sample_names(ASV)

ps <- phyloseq(ASV, md, tax_tab)
ps

saveRDS(ps, file = "phyloseq.rds")
readRDS("phyloseq.rds")


##cleanup
Ritriclean <- ps %>%
  subset_taxa(
    Kingdom == "Bacteria" &
      Family  != "Mitochondria" &
      Class   != "Chloroplast" &
      Kingdom   != "NA"
  )

Ritriclean
saveRDS(Ritriclean, file = "phyloseq_for_ancombc.rds")

sort(sample_sums(Ritriclean))


#Rarefy
Ritrirarefy<-rarefy_even_depth(Ritriclean, sample.size = 14840, rngseed = 14, trimOTUs = T)
saveRDS(Ritrirarefy, file = "phyloseq_for_alpha&beta.rds")

sort(sample_sums(Ritrirarefy))

ASVRitrirarefy =otu_table(Ritrirarefy)
ASVRitrirarefyt <- t(ASVRitrirarefy)

write.csv(ASVRitrirarefy, "ASVRitrirarefy.csv")

write.csv(ASVRitrirarefyt, "ASVRitrirarefyt.csv")

library("rstatix")
library("vegan")
library("picante")

library("ggpubr")

library("ggplotify")


#Alpha diversity
richness <- estimate_richness(Ritrirarefy)
head(richness)
write.csv(richness, "AlphaRitri.csv")

Alpha <- read.csv("AlphaRitri.csv")
#pooled
library(rstatix)
pooledkruskal <-kruskal_test(Shannon ~ Waterbody, data = Alpha)

# Planned pairwise 
my_pairspooled <- list(c("Niobrara River","Elkhorn River"), c("Elkhorn Tributary","Elkhorn River"), c("Niobrara Tributary","Niobrara River"), c("Niobrara Tributary","Elkhorn Tributary"))

pooledpairs <- pairwise_wilcox_test(
  Alpha, Shannon ~ Waterbody,
  comparisons = my_pairspooled,
  p.adjust.method = "BH", # FDR across the 4 tests
  detailed = TRUE
)


palpha<- ggplot(Alpha, aes(x = factor(Waterbody, levels = c(
  "Elkhorn River", "Elkhorn Tributary", "Niobrara River", "Niobrara Tributary"
)), 
y = Observed, fill = Waterbody)) +
  geom_boxplot(alpha = 0.7) +
  geom_jitter(width = 0.2, size = 1.5, aes(color = Waterbody)) +
  scale_fill_manual(values = c(
    "Elkhorn River" = "#009E73",
    "Elkhorn Tributary" = "#FDB462",
    "Niobrara River" = "#56B4E9",
    "Niobrara Tributary" = "#E7298A"
  )) +
  scale_color_manual(values = c(
    "Elkhorn River" = "#009E73",
    "Elkhorn Tributary" = "#FDB462",
    "Niobrara River" = "#56B4E9",
    "Niobrara Tributary" = "#E7298A"
  )) +
  labs(
    title = "",
    y = "Alpha Diversity Index: Observed",
    x = ""
  ) +
  theme_minimal() +
  theme(
    axis.title.x = element_text(size = 12),
    axis.text.x = element_text(size = 12, angle = 30, hjust = 1),
    axis.title.y = element_text(size = 12),
    axis.text.y = element_text(size = 12),
    legend.title = element_text(size = 12, face = "bold"),
    legend.text = element_text(size = 12),
    legend.key.size = unit(0.7, "cm")
  )

#Alpha diversity Compartment specific
# Make sure  grouping vars are factors
Alpha$Waterbody   <- factor(Alpha$Waterbody)
Alpha$Compartment <- factor(Alpha$Compartment)

# 2. Load ARTool and fit the model once
library(ARTool)
art_model <- art(Shannon ~ Compartment * Waterbody, data = Alpha)

# 3. Check the ANOVA table
summary(art_model)     # gives you the aligned ranks summary
anova(art_model)       # Type III tests on the aligned model

# 4. Extract the linear model for the interaction
art_int <- artlm(art_model, "Compartment:Waterbody")

# 5. Use emmeans on that artlm object
library(emmeans)
em <- emmeans(art_int, ~ Waterbody | Compartment)


# Order
levels(em)$Waterbody
# [1] "Elkhorn River" "Elkhorn Tributary" "Niobrara River" "Niobrara Tributary"

# library(emmeans)

# confirm the order of levels (columns) emmeans expects
wb_levs <- levels(em)$Waterbody
wb_levs
# [1] "Elkhorn River" "Elkhorn Tributary" "Niobrara River" "Niobrara Tributary"

wanted <- list("Elkhorn River - Niobrara River"         = setNames(c( 1,  0, -1,  0), wb_levs),
               "Elkhorn River - Elkhorn Tributary"      = setNames(c( 1, -1,  0,  0), wb_levs),
               "Niobrara River - Niobrara Tributary"    = setNames(c( 0,  0,  1, -1), wb_levs),"Elkhorn Tributary - Niobrara Tributary" = setNames(c( 0,  1,  0, -1), wb_levs)
)

res4 <- emmeans::contrast(em, method = wanted, adjust = "BH")  # BH = FDR
summary(res4)

#Compartment wise graphs

# packages
library(ggplot2)
library(ggpubr)   
library(dplyr)
library(tidyr)

# ----- ordering -----
Alpha$Compartment <- factor(Alpha$Compartment, levels = c("Biofilm","Sediment","Water"))
Alpha$Waterbody   <- factor(Alpha$Waterbody,
                            levels = c("Elkhorn River","Elkhorn Tributary",
                                       "Niobrara River","Niobrara Tributary"))

# ----- colours (yours) -----
wb_cols <- c(
  "Elkhorn River"      = "#009E73",
  "Elkhorn Tributary"  = "#FDB462",
  "Niobrara River"     = "#56B4E9",
  "Niobrara Tributary" = "#E7298A"
)

# ----- panel letters (A/B/C) -----
comp_tag <- data.frame(
  Compartment = factor(c("Biofilm","Sediment","Water"), levels = levels(Alpha$Compartment)),
  Waterbody   = levels(Alpha$Waterbody)[1],
  tag         = c("A","B","C")
)

# ================================
# Build the bracket table from your emmeans contrasts (res4)
# res4 should be: contrast(em, method = wanted, adjust = "BH")
# ================================
res4_df <- summary(res4) |> 
  as.data.frame() |>
  separate(contrast, into = c("group1","group2"), sep = " - ") |>
  # make star labels the same way you report them
  mutate(sig_lab = case_when(
    p.value < 0.001 ~ "***",
    p.value < 0.01  ~ "**",
    p.value < 0.05  ~ "*",
    TRUE            ~ ""
  )) |>
  filter(sig_lab != "") |>             # keep only significant → no line if no star
  rename(p.adj = p.value)

# y-positions per facet (stack nicely above the tallest point)
yrng <- Alpha |>
  group_by(Compartment) |>
  summarise(ymax = max(Shannon, na.rm = TRUE),
            span = diff(range(Shannon, na.rm = TRUE)), .groups = "drop") |>
  mutate(span = ifelse(is.finite(span) & span > 0, span, 1))  # safe default

brk <- res4_df |>
  left_join(yrng, by = "Compartment") |>
  group_by(Compartment) |>
  arrange(p.adj, .by_group = TRUE) |>
  mutate(y.position = ymax + (row_number()) * 0.08 * span) |>
  ungroup()

# wide space for gaps in strip labels
emsp <- "\u2003"   # EM SPACE 

comp_labs <- c(
  Biofilm  = paste0("A.", emsp, emsp, "Biofilm"),
  Sediment = paste0("B.", emsp, emsp, "Sediment"),
  Water    = paste0("C.", emsp, emsp, "Water")
)

p_shannon_art <-
  ggplot(Alpha, aes(x = Waterbody, y = Shannon, fill = Waterbody)) +
  facet_wrap(~ Compartment, scales = "free_x",
             labeller = as_labeller(comp_labs)) +   # A./B./C. with big gap
  geom_boxplot(outlier.shape = NA, alpha = 0.8, colour = "black", width = 0.65) +
  geom_jitter(position = position_jitter(width = 0.18),
              size = 0.5, colour = "black", alpha = 0.55) +
  scale_fill_manual(values = wb_cols) +
  stat_pvalue_manual(
    data = brk, label = "sig_lab",
    y.position = "y.position", xmin = "group1", xmax = "group2",
    tip.length = 0.02, bracket.size = 0.35
  ) +
  scale_y_continuous(expand = expansion(mult = c(0.02, 0.15))) +
  theme_bw(base_size = 12) +
  theme(
    strip.text.x    = element_text(hjust = 0, face = "bold", size = 12),  # keep left so A. hugs the edge
    axis.text.x     = element_text(angle = 30, hjust = 1),
    legend.position = "right",
    plot.title      = element_text(hjust = 0.5, face = "bold")
  ) +
  labs(title = "",
       x = "", y = "Alpha Diversity Index: Shannon", fill = "Waterbody")
p_shannon_art


#Beta Diversity pooled

ps_use <- Ritrirarefy 

# 1) Distance + alignment (use the same names you'll model with)
bray_dist <- phyloseq::distance(ps_use, method = "bray")

beta <- data.frame(sample_data(ps_use))
beta$SampleID <- rownames(beta)

labs <- attr(bray_dist, "Labels")
beta <- beta[match(labs, beta$SampleID), , drop = FALSE]
stopifnot(identical(rownames(beta), labs))  # <-- critical

# 2) Global pooled PERMANOVA for Waterbody (aggregate; no compartment control)
set.seed(1)
adonis_res <- adonis2(bray_dist ~ Waterbody, data = beta, permutations = 999)
print(adonis_res)

# 3) Planned pairwise (pooled; aggregate)
planned_pairs_betawby <- list(
  c("Elkhorn River",       "Elkhorn Tributary"),
  c("Niobrara River",      "Niobrara Tributary"),
  c("Elkhorn River",       "Niobrara River"),
  c("Elkhorn Tributary",   "Niobrara Tributary")
)

bray_mat <- as.matrix(bray_dist)

# 4) Run pairwise PERMANOVA on planned comparisons
pairwise_results_betawby <- do.call(rbind, lapply(planned_pairs_betawby, function(pair) {
  sub_idx  <- beta$Waterbody %in% pair
  sub_mat  <- bray_mat[sub_idx, sub_idx, drop = FALSE]
  sub_dist <- as.dist(sub_mat)
  
  ad <- adonis2(
    sub_dist ~ Waterbody,
    data         = beta[sub_idx, ],
    permutations = 999   # same as your global test
  )
  
  data.frame(
    Group1 = pair[1],
    Group2 = pair[2],
    F      = ad$F[1],
    R2     = ad$R2[1],
    p      = ad$`Pr(>F)`[1]
  )
}))



pairwise_results_betawby$p_adj <- p.adjust(pairwise_results_betawby$p, method = "holm")
pairwise_results_betawby


#Beta diversity compartment wise



library(phyloseq)
library(vegan)
library(dplyr)
library(tibble)

#ps_use is just another term i used for Ritrirarefy

bray_dist <- phyloseq::distance(ps_use, method = "bray")


# Get metadata from phyloseq
meta <- as(sample_data(ps_use), "data.frame")

meta$Compartment <- trimws(meta$Compartment)

# Reorder rows to match distance matrix labels
labs <- attr(bray_dist, "Labels")
meta <- meta[labs, , drop = FALSE]

stopifnot(identical(rownames(meta), labs))

# Make sure factors are clean (edit levels if needed)
meta$Compartment <- factor(meta$Compartment,
                           levels = c("Biofilm", "Sediment", "Water"))



meta$Waterbody <- factor(
  meta$Waterbody,
  levels = c("Niobrara River",
             "Elkhorn River",
             "Niobrara Tributary",
             "Elkhorn Tributary")
)


planned_pairs <- list(
  c("Niobrara River",     "Elkhorn River"),      # NR – ER
  c("Elkhorn Tributary",  "Elkhorn River"),      # ET – ER
  c("Niobrara Tributary", "Niobrara River"),     # NT – NR
  c("Elkhorn Tributary",  "Niobrara Tributary")  # ET – NT
)


## Helper: pairwise PERMANOVA for specific pairs

pairwise_permanova2 <- function(dist_obj, meta_df, group_col = "Waterbody",
                                pairs, nperm = 999) {
  g   <- meta_df[[group_col]]
  out <- vector("list", length(pairs))
  
  for (i in seq_along(pairs)) {
    g1 <- pairs[[i]][1]
    g2 <- pairs[[i]][2]
    
    keep <- g %in% c(g1, g2)
    
    # If too few samples, return NA row
    if (sum(keep) < 4) {
      out[[i]] <- tibble(
        Group1   = g1,
        Group2   = g2,
        contrast = paste(g1, "vs", g2),
        F        = NA_real_,
        R2       = NA_real_,
        p        = NA_real_
      )
      next
    }
    
    sub_meta <- droplevels(meta_df[keep, , drop = FALSE])
    sub_dist <- as.dist(as.matrix(dist_obj)[keep, keep])
    
    sub_meta$group <- sub_meta[[group_col]]
    
    ad <- adonis2(sub_dist ~ group,
                  data = sub_meta,
                  permutations = nperm)
    
    out[[i]] <- tibble(
      Group1   = g1,
      Group2   = g2,
      contrast = paste(g1, "vs", g2),
      F        = ad$F[1],
      R2       = ad$R2[1],
      p        = ad$`Pr(>F)`[1]
    )
  }
  
  bind_rows(out)
}


## 4) PERMANOVA within each compartment
##    - test Waterbody effect (global)
##    - planned pairwise contrasts
##    - betadisper for dispersion

set.seed(1)

comp_levels        <- c("Biofilm", "Sediment", "Water")
global_by_comp     <- list()
pairwise_by_comp   <- list()

for (comp in comp_levels) {
  message("Compartment: ", comp)
  
  in_comp <- meta$Compartment == comp
  
  # subset distance + metadata
  dist_sub <- as.dist(as.matrix(bray_dist)[in_comp, in_comp])
  meta_sub <- droplevels(meta[in_comp, , drop = FALSE])
  
  # skip if too few samples or only one waterbody present
  if (nrow(meta_sub) < 4 || nlevels(meta_sub$Waterbody) < 2) {
    global_by_comp[[comp]] <- tibble(
      Compartment = comp,
      term        = "Waterbody",
      F           = NA_real_,
      R2          = NA_real_,
      p           = NA_real_,
      disp_p      = NA_real_
    )
    
    pairwise_by_comp[[comp]] <- tibble(
      Compartment = comp,
      Group1      = NA_character_,
      Group2      = NA_character_,
      contrast    = NA_character_,
      F           = NA_real_,
      R2          = NA_real_,
      p           = NA_real_,
      p_adj_BH    = NA_real_
    )
    next
  }
  
  ## 4a) Homogeneity of dispersion (betadisper)
  bd    <- betadisper(dist_sub, meta_sub$Waterbody)
  bd_pt <- permutest(bd, permutations = 999)
  disp_p <- bd_pt$tab$`Pr(>F)`[1]
  
  ## 4b) Global PERMANOVA: Waterbody within this Compartment
  global <- adonis2(dist_sub ~ Waterbody,
                    data = meta_sub,
                    permutations = 999)
  
  global_by_comp[[comp]] <- tibble(
    Compartment = comp,
    term        = "Waterbody",
    F           = global$F[1],
    R2          = global$R2[1],
    p           = global$`Pr(>F)`[1],
    disp_p      = disp_p
  )
  
  ## 4c) Planned pairwise contrasts (4 pairs)
  pw <- pairwise_permanova2(
    dist_obj  = dist_sub,
    meta_df   = meta_sub,
    group_col = "Waterbody",
    pairs     = planned_pairs,
    nperm     = 999
  ) %>%
    mutate(
      Compartment = comp,
      p_adj_BH    = p.adjust(p, method = "BH")   # BH within this compartment (4 tests)
    )
  
  pairwise_by_comp[[comp]] <- pw
}

# Bind all compartments together
global_by_comp   <- bind_rows(global_by_comp)
pairwise_by_comp <- bind_rows(pairwise_by_comp)


#beta diversity graphs

# global limits so this plot lines up with others if needed
xr <- range(nmds_df$NMDS1, na.rm = TRUE)
yr <- range(nmds_df$NMDS2, na.rm = TRUE)

p_all <- ggplot(nmds_df, aes(NMDS1, NMDS2)) +
  # 95% ellipses by Waterbody (dashed, semi-transparent)
  stat_ellipse(aes(color = Waterbody), type = "norm", level = 0.95,
               linewidth = 0.8, linetype = 2, alpha = 0.6) +
  # points: color/fill by Waterbody, shape by Compartment
  geom_point(aes(color = Waterbody, fill = Waterbody, shape = Compartment),
             size = 2, stroke = 0.7, alpha = 0.7) +
  scale_shape_manual(values = shape_map, name = "Compartment") +
  scale_color_manual(values = wb_cols, name = "Waterbody") +
  scale_fill_manual(values = wb_cols,  name = "Waterbody") +
  coord_equal() +  # same scales + 1:1 aspect
  labs(x = "NMDS1", y = "NMDS2") +
  theme_bw(base_size = 12) +
  theme(panel.grid.minor = element_blank()) +
  # show color legend (waterbodies) and shape legend (compartments) separately
  guides(color = guide_legend(order = 1, override.aes = list(shape = 16, alpha = 1)),
         fill  = "none",
         shape = guide_legend(order = 2)) +
  annotate("text", x = xr[1], y = yr[2],
           label = paste0("Stress = ", round(nmds$stress, 3)),
           hjust = 0, vjust = 1, size = 3.5)

p_all

## Ensure Waterbody factor order
meta$Waterbody <- factor(
  meta$Waterbody,
  levels = c("Elkhorn River",
             "Elkhorn Tributary",
             "Niobrara River",
             "Niobrara Tributary")
)

comp_levels    <- c("Biofilm","Sediment","Water")

ord_list       <- list()
centroid_list  <- list()
stress_list    <- list()

set.seed(123)

for (comp in comp_levels) {
  message("Running NMDS for compartment: ", comp)
  
  in_comp   <- meta$Compartment == comp
  meta_sub  <- droplevels(meta[in_comp, , drop = FALSE])
  bray_sub  <- as.dist(as.matrix(bray_dist)[in_comp, in_comp])
  
  nmds_comp <- metaMDS(bray_sub,
                       k    = 2,
                       trymax = 200,
                       autotransform = FALSE,
                       trace = FALSE)
  
  scr <- as.data.frame(scores(nmds_comp, display = "sites", choices = 1:2))
  scr$SampleID <- rownames(scr)
  
  ord_sub <- scr %>%
    left_join(meta_sub %>% rownames_to_column("SampleID"),
              by = "SampleID") %>%
    mutate(
      Compartment = comp
    ) %>%
    group_by(Waterbody) %>%
    mutate(
      dist_to_centroid = sqrt(
        (NMDS1 - mean(NMDS1))^2 +
          (NMDS2 - mean(NMDS2))^2
      )
    ) %>%
    ungroup()
  
  centroid_sub <- ord_sub %>%
    group_by(Compartment, Waterbody) %>%
    summarise(
      NMDS1 = mean(NMDS1),
      NMDS2 = mean(NMDS2),
      .groups = "drop"
    )
  ord_list[[comp]]      <- ord_sub
  centroid_list[[comp]] <- centroid_sub
  stress_list[[comp]]   <- stress_sub
}


ord_df_all    <- bind_rows(ord_list)
centroids_all <- bind_rows(centroid_list)
stress_df_all <- bind_rows(stress_list)

wb_cols <- c(
  "Elkhorn River"      = "#009E73",
  "Elkhorn Tributary"  = "#FDB462",
  "Niobrara River"     = "#56B4E9",
  "Niobrara Tributary" = "#E7298A"
)

comp_labels <- c(
  "Biofilm"  = "A.  Biofilm",
  "Sediment" = "B.  Sediment",
  "Water"    = "C.  Water"
)

p_nmds_sep <- ggplot(
  ord_df_all,
  aes(x = NMDS1, y = NMDS2,
      color = Waterbody, fill = Waterbody, group = Waterbody)
) +
  stat_ellipse(
    type = "norm", level = 0.95,
    geom  = "polygon",
    alpha = 0.12,
    color = NA
  ) +
  stat_ellipse(
    type = "t", level = 0.95,
    linewidth = 0.7,
    show.legend = FALSE
  ) +
  geom_point(size = 2, alpha = 0.85) +
  geom_point(
    data = centroids_all,
    aes(x = NMDS1, y = NMDS2, color = Waterbody),
    inherit.aes = FALSE,
    shape = 4,
    stroke = 1.1,
    size   = 3,
    show.legend = FALSE
  ) +
  facet_wrap(
    ~ Compartment,
    labeller = labeller(Compartment = comp_labels),
    scales = "free"
  ) +
  scale_color_manual(values = wb_cols, name = "Waterbody") +
  scale_fill_manual(values  = wb_cols, guide = "none") +
  labs(
    x = "NMDS1",
    y = "NMDS2"
  ) +
  theme_bw() +
  theme(
    panel.grid.major = element_line(colour = "grey90"),
    panel.grid.minor = element_line(colour = "grey95"),
    strip.background = element_rect(fill = "grey90"),
    strip.text       = element_text(face = "bold"),
    legend.title     = element_text(face = "plain"),
    axis.title       = element_text(face = "bold"),
    legend.position  = "right"
  )

p_nmds_sep

write.csv(ord_df_all,"ord_df_all")

stress_manual <- tibble::tibble(
  Compartment = c("Biofilm","Sediment","Water"),
  NMDS1 = c(0.2, 0.5, 0.5),   # your chosen x per facet
  NMDS2 = c(-0.7, -0.9, -0.4),
  label = c("Stress = 0.140","Stress = 0.091","Stress = 0.098")
)

p_nmds_sep +
  geom_text(
    data = stress_manual,
    aes(NMDS1, NMDS2, label = label),
    inherit.aes = FALSE,
    hjust = 1, vjust = 0,
    size  = 3
  )


###Differential Abundance using ANCOM-BC pooled Compartments

library(phyloseq)
library(ANCOMBC)
library(dplyr)
library(tidyr)
library(ggplot2)
library(forcats)

# 1) Collapse to Family
ps_family <- tax_glom(Ritriclean, taxrank = "Family", NArm = TRUE)

#here we had 506 taxa

# 2) Run ANCOM-BC2 (raw counts, no rarefaction)
res_fam <- ancombc2(
  data        = ps_family,
  tax_level   = "Family",
  fix_formula = "Waterbody",
  group       = "Waterbody",
  p_adj_method= "BH",
  prv_cut     = 0.10,
  lib_cut     = 1000,
  s0_perc     = 0.05,
  pseudo_sens = TRUE,
  pairwise    = TRUE,
  trend       = FALSE
)


# 3) Extract the pairwise table
pw_fam <- res_fam$res_pair

write.csv(pw_fam, "pw_fam.csv")

library(dplyr)
library(tidyr)
library(pheatmap)

#WaterbodyNiobrara Tributary_WaterbodyElkhorn Tributary
pw_trial <- pw_fam %>%
  select(
    taxon,
    
    # EXACT lfc columns
    `lfc_WaterbodyElkhorn Tributary`,
    `lfc_WaterbodyNiobrara River`,
    `lfc_WaterbodyNiobrara Tributary_WaterbodyElkhorn Tributary`,
    `lfc_WaterbodyNiobrara Tributary_WaterbodyNiobrara River`,
    
    # EXACT diff columns
    `diff_WaterbodyElkhorn Tributary`,
    `diff_WaterbodyNiobrara River`,
    `diff_WaterbodyNiobrara Tributary_WaterbodyElkhorn Tributary`,
    `diff_WaterbodyNiobrara Tributary_WaterbodyNiobrara River`,
    
    # EXACT p columns
    `p_WaterbodyElkhorn Tributary`,
    `p_WaterbodyNiobrara River`,
    `p_WaterbodyNiobrara Tributary_WaterbodyElkhorn Tributary`,
    `p_WaterbodyNiobrara Tributary_WaterbodyNiobrara River`,
    
    # EXACT q columns
    `q_WaterbodyElkhorn Tributary`,
    `q_WaterbodyNiobrara River`,
    `q_WaterbodyNiobrara Tributary_WaterbodyElkhorn Tributary`,
    `q_WaterbodyNiobrara Tributary_WaterbodyNiobrara River`
  ) %>%
  pivot_longer(
    cols = -taxon,
    names_to = c("metric", "contrast"),
    names_pattern = "(lfc|diff|p|q)_Waterbody(.+)"
  ) %>%
  pivot_wider(names_from = metric, values_from = value) %>%
  mutate(
    contrast = case_when(
      contrast == "Elkhorn Tributary" ~ "ET vs ER",
      contrast == "Niobrara River"     ~ "NR vs ER",
      contrast == "Niobrara Tributary_WaterbodyNiobrara River" ~ "NT vs NR",
      contrast == "Niobrara Tributary_WaterbodyElkhorn Tributary" ~ "NT vs ET",
      TRUE ~ contrast
    ))

write.csv(pw_trial, "pw_trial.csv")

# BHall4 coorection (compartments pooled/allwatfam)

library(dplyr)

alpha <- 0.05
planned <- c("NR vs ER","ET vs ER","NT vs NR","NT vs ET")

# Keep the original mdFDR q from ANCOM-BC2
pw_all <- pw_trial %>%
  mutate(q_mdFDR_all6 = q)  # rename for clarity

# Compute BH across ONLY the 4 planned contrasts (all 4 together)
q_planned_all <- pw_all %>%
  filter(contrast %in% planned) %>%
  mutate(q_BH_planned_all4 = p.adjust(p, method = "BH")) %>%
  select(taxon, contrast, q_BH_planned_all4)


# 3) Join back and build direction + significance flags
pw_final <- pw_all %>%
  left_join(q_planned_all, by = c("taxon","contrast")) %>%
  mutate(
    # Direction labels from LFC sign
    left  = sub(" vs .*", "", contrast),
    right = sub("^.* vs ", "", contrast),
    direction = case_when(
      lfc >  0 ~ paste0(left,  " > ", right),
      lfc <  0 ~ paste0(right, " > ", left),
      TRUE      ~ "no change"
    ),
    # Significance flags
    sig_mdFDR_all6      = q_mdFDR_all6 <= alpha,
    sig_BH_planned_all4 = !is.na(q_BH_planned_all4) & q_BH_planned_all4 <= alpha
  ) %>%
  select(
    taxon, contrast, lfc, p,
    q_mdFDR_all6, q_BH_planned_all4,
    direction, sig_mdFDR_all6, sig_BH_planned_all4, diff
  )

write.csv(pw_final, "pw_with_mdFDR_and_planned_BH.csv", row.names = FALSE)


library(readr)
library(pheatmap)
library(RColorBrewer)

# waterbodiesfamht contain lfc>2
# 1) Read
tabwaterbodies <- readr::read_csv("waterbodiesfamht.csv", show_col_types = FALSE)

# 2) Keep/Order contrasts
contrasts <- c("NR vs ER","ET vs ER","NT vs NR","NT vs ET")
tabwaterbodies <- tabwaterbodies[, c("Family", contrasts)]

# 3) Build numeric LFC matrix and star overlay from the asterisked cells
lfcwaterbodies   <- as.matrix(apply(tabwaterbodies[contrasts], 2, function(x) as.numeric(sub("\\*", "", x))))
stars <- as.matrix(apply(tabwaterbodies[contrasts], 2, function(x) ifelse(grepl("\\*", x), "*", "")))
rownames(lfcwaterbodies ) <- rownames(stars) <- tabwaterbodies$Family

# 4) Colors & symmetric breaks
pal <- colorRampPalette(rev(brewer.pal(11, "RdBu")))(100)
L <- max(abs(lfcwaterbodies), na.rm = TRUE); if(!is.finite(L) || L == 0) L <- 1
breaks <- seq(-L, L, length.out = 101)

# 5) Plot
pheatmap::pheatmap(
  lfcwaterbodies,
  color           = pal,
  breaks          = breaks,
  cluster_rows    = FALSE,
  cluster_cols    = FALSE,
  display_numbers = stars,
  number_color    = "black",
  fontsize_number = 10,
  fontsize_row    = 8,
  fontsize_col    = 10,
  na_col          = "grey90",
  border_color    = "black",
  angle_col       = 0,
  treeheight_col  = 0,
  main            = ""
)


###Differential abundance compartment specific
#biofilm

library(phyloseq)
library(ANCOMBC)
library(dplyr)
library(tidyr)
library(tibble)    # for column_to_rownames()
library(pheatmap)

# 1. Subset to Biofilm
ps_bio <- subset_samples(ps_family, Compartment == "Biofilm")

# 2. Run ANCOM-BC2 comparing waterbodies
res_bio <- ancombc2(
  data        = ps_bio,
  tax_level   = "Family",
  fix_formula = "Waterbody",
  group       = "Waterbody",
  p_adj_method= "BH",
  prv_cut     = 0.10,
  lib_cut     = 1000,
  s0_perc     = 0.05,
  pseudo_sens = TRUE,
  pairwise    = TRUE,
  trend       = FALSE
)

# Map raw contrast labels -> short labels
contrast_map <- c(
  "Elkhorn Tributary"                                   = "ET vs ER",  # vs reference ER
  "Niobrara River"                                      = "NR vs ER",  # vs reference ER
  "Niobrara Tributary_WaterbodyNiobrara River"          = "NT vs NR",
  "Niobrara Tributary_WaterbodyElkhorn Tributary"       = "NT vs ET"
)
contrast_order <- c("NR vs ER", "ET vs ER", "NT vs NR", "NT vs ET")

# 3) Extract the pairwise table
pw_bio <- res_bio$res_pair

write.csv(pw_fam, "pw_fam.csv")

library(dplyr)
library(tidyr)
library(pheatmap)

#WaterbodyNiobrara Tributary_WaterbodyElkhorn Tributary
pw_bio1 <- pw_bio %>%
  select(
    taxon,
    
    # EXACT lfc columns
    `lfc_WaterbodyElkhorn Tributary`,
    `lfc_WaterbodyNiobrara River`,
    `lfc_WaterbodyNiobrara Tributary_WaterbodyElkhorn Tributary`,
    `lfc_WaterbodyNiobrara Tributary_WaterbodyNiobrara River`,
    
    # EXACT diff columns
    `diff_WaterbodyElkhorn Tributary`,
    `diff_WaterbodyNiobrara River`,
    `diff_WaterbodyNiobrara Tributary_WaterbodyElkhorn Tributary`,
    `diff_WaterbodyNiobrara Tributary_WaterbodyNiobrara River`,
    
    # EXACT p columns
    `p_WaterbodyElkhorn Tributary`,
    `p_WaterbodyNiobrara River`,
    `p_WaterbodyNiobrara Tributary_WaterbodyElkhorn Tributary`,
    `p_WaterbodyNiobrara Tributary_WaterbodyNiobrara River`,
    
    # EXACT q columns
    `q_WaterbodyElkhorn Tributary`,
    `q_WaterbodyNiobrara River`,
    `q_WaterbodyNiobrara Tributary_WaterbodyElkhorn Tributary`,
    `q_WaterbodyNiobrara Tributary_WaterbodyNiobrara River`
  ) %>%
  pivot_longer(
    cols = -taxon,
    names_to = c("metric", "contrast"),
    names_pattern = "(lfc|diff|p|q)_Waterbody(.+)"
  ) %>%
  pivot_wider(names_from = metric, values_from = value) %>%
  mutate(
    contrast = case_when(
      contrast == "Elkhorn Tributary" ~ "ET vs ER",
      contrast == "Niobrara River"     ~ "NR vs ER",
      contrast == "Niobrara Tributary_WaterbodyNiobrara River" ~ "NT vs NR",
      contrast == "Niobrara Tributary_WaterbodyElkhorn Tributary" ~ "NT vs ET",
      TRUE ~ contrast
    ))


# Keep original ANCOM-BC2 mdFDR q (over all 6 pairwise)
pw_biofam <- pw_bio1 %>%
  mutate(q_mdFDR_all6 = q)

# Compute BH across ONLY the 4 planned contrasts (all four together)
# ---- After you've created pw_funallwaterbodytrial ----
library(dplyr)

alpha <- 0.05
planned <- c("NR vs ER","ET vs ER","NT vs NR","NT vs ET")

rm()
q_planned_biofam <- pw_biofam %>%
  filter(contrast %in% planned) %>%
  mutate(q_BH_planned_all4 = p.adjust(p, method = "BH")) %>%
  select(taxon, contrast, q_BH_planned_all4)

# 3) Join planned q's back; build direction + significance flags
pw_biofam_final <- pw_biofam  %>%
  left_join(q_planned_biofam, by = c("taxon","contrast")) %>%
  mutate(
    direction = case_when(
      lfc >  0 ~ paste0(sub(" vs .*", "", contrast),  " > ",
                        sub("^.* vs ", "", contrast)),
      lfc <  0 ~ paste0(sub("^.* vs ", "", contrast), " > ",
                        sub(" vs .*", "", contrast)),
      TRUE      ~ "no change"
    ),
    sig_mdFDR_all6      = q_mdFDR_all6 <= alpha,
    sig_BH_planned_all4 = !is.na(q_BH_planned_all4) & q_BH_planned_all4 <= alpha
  ) %>%
  select(
    taxon, contrast, lfc, p,
    q_mdFDR_all6, q_BH_planned_all4,
    direction, sig_mdFDR_all6, sig_BH_planned_all4, diff
  )

# 4) Export full table (all contrasts/taxa)
write.csv(pw_biofam_final, "pw_biofam_with_mdFDR_and_planned_BH.csv", row.names = FALSE)




#Biofilmht contain lfc>2.5
#28 significant families ;lfc>1 in atleast 1 contrast removed unknown family and also families with alphabet


biohttable <-read.csv("biohttableN.csv")

# Minimal heatmap from biohttable.csv with inline "*" flags

library(readr)
library(pheatmap)
library(RColorBrewer)

# 1) Read
tab <- readr::read_csv("biohttableN.csv", show_col_types = FALSE)

# 2) Keep/Order contrasts
contrasts <- c("NR vs ER","ET vs ER","NT vs NR","NT vs ET")
tab <- tab[, c("Family", contrasts)]

# 3) Build numeric LFC matrix and star overlay from the asterisked cells
lfc   <- as.matrix(apply(tab[contrasts], 2, function(x) as.numeric(sub("\\*", "", x))))
stars <- as.matrix(apply(tab[contrasts], 2, function(x) ifelse(grepl("\\*", x), "*", "")))
rownames(lfc) <- rownames(stars) <- tab$Family

# 4) Colors & symmetric breaks
pal <- colorRampPalette(rev(brewer.pal(11, "RdBu")))(100)
L <- max(abs(lfc), na.rm = TRUE); if(!is.finite(L) || L == 0) L <- 1
breaks <- seq(-L, L, length.out = 101)

# 5) Plot
pheatmap::pheatmap(
  lfc,
  color           = pal,
  breaks          = breaks,
  cluster_rows    = FALSE,
  cluster_cols    = FALSE,
  display_numbers = stars,
  number_color    = "black",
  fontsize_number = 10,
  fontsize_row    = 8,
  fontsize_col    = 10,
  na_col          = "grey90",
  border_color    = "black",
  angle_col       = 0,
  treeheight_col  = 0,
  main            = ""
)

#do the same step for sediment and water

ps_sed <- subset_samples(ps_family, Compartment == "Sediment")

# 2. Run ANCOM-BC2 comparing waterbodies
res_sed <- ancombc2(
  data        = ps_sed,
  tax_level   = "Family",
  fix_formula = "Waterbody",
  group       = "Waterbody",
  p_adj_method= "BH",
  prv_cut     = 0.10,
  lib_cut     = 1000,
  s0_perc     = 0.05,
  pseudo_sens = TRUE,
  pairwise    = TRUE,
  trend       = FALSE
)

# Define compartment label
comp <- "Sediment"

# Map raw contrast labels -> short labels
contrast_map <- c(
  "Elkhorn Tributary"                                   = "ET vs ER",  # vs reference ER
  "Niobrara River"                                      = "NR vs ER",  # vs reference ER
  "Niobrara Tributary_WaterbodyNiobrara River"          = "NT vs NR",
  "Niobrara Tributary_WaterbodyElkhorn Tributary"       = "NT vs ET"
)
contrast_order <- c("NR vs ER", "ET vs ER", "NT vs NR", "NT vs ET")

pw_sed1 <- res_sed$res_pair

library(dplyr)
library(tidyr)
library(pheatmap)

#WaterbodyNiobrara Tributary_WaterbodyElkhorn Tributary
pw_sed2 <- pw_sed1 %>%
  select(
    taxon,
    
    # EXACT lfc columns
    `lfc_WaterbodyElkhorn Tributary`,
    `lfc_WaterbodyNiobrara River`,
    `lfc_WaterbodyNiobrara Tributary_WaterbodyElkhorn Tributary`,
    `lfc_WaterbodyNiobrara Tributary_WaterbodyNiobrara River`,
    
    # EXACT diff columns
    `diff_WaterbodyElkhorn Tributary`,
    `diff_WaterbodyNiobrara River`,
    `diff_WaterbodyNiobrara Tributary_WaterbodyElkhorn Tributary`,
    `diff_WaterbodyNiobrara Tributary_WaterbodyNiobrara River`,
    
    # EXACT p columns
    `p_WaterbodyElkhorn Tributary`,
    `p_WaterbodyNiobrara River`,
    `p_WaterbodyNiobrara Tributary_WaterbodyElkhorn Tributary`,
    `p_WaterbodyNiobrara Tributary_WaterbodyNiobrara River`,
    
    # EXACT q columns
    `q_WaterbodyElkhorn Tributary`,
    `q_WaterbodyNiobrara River`,
    `q_WaterbodyNiobrara Tributary_WaterbodyElkhorn Tributary`,
    `q_WaterbodyNiobrara Tributary_WaterbodyNiobrara River`
  ) %>%
  pivot_longer(
    cols = -taxon,
    names_to = c("metric", "contrast"),
    names_pattern = "(lfc|diff|p|q)_Waterbody(.+)"
  ) %>%
  pivot_wider(names_from = metric, values_from = value) %>%
  mutate(
    contrast = case_when(
      contrast == "Elkhorn Tributary" ~ "ET vs ER",
      contrast == "Niobrara River"     ~ "NR vs ER",
      contrast == "Niobrara Tributary_WaterbodyNiobrara River" ~ "NT vs NR",
      contrast == "Niobrara Tributary_WaterbodyElkhorn Tributary" ~ "NT vs ET",
      TRUE ~ contrast
    ))


# Keep original ANCOM-BC2 mdFDR q (over all 6 pairwise)
pw_sedfam <- pw_sed2 %>%
  mutate(q_mdFDR_all6 = q)

# Compute BH across ONLY the 4 planned contrasts (all four together)
# ---- After you've created pw_funallwaterbodytrial ----
library(dplyr)

alpha <- 0.05
planned <- c("NR vs ER","ET vs ER","NT vs NR","NT vs ET")

rm()
q_planned_sedfam <- pw_sedfam %>%
  filter(contrast %in% planned) %>%
  mutate(q_BH_planned_all4 = p.adjust(p, method = "BH")) %>%
  select(taxon, contrast, q_BH_planned_all4)

# 3) Join planned q's back; build direction + significance flags
pw_sedfam_final <- pw_sedfam  %>%
  left_join(q_planned_sedfam, by = c("taxon","contrast")) %>%
  mutate(
    direction = case_when(
      lfc >  0 ~ paste0(sub(" vs .*", "", contrast),  " > ",
                        sub("^.* vs ", "", contrast)),
      lfc <  0 ~ paste0(sub("^.* vs ", "", contrast), " > ",
                        sub(" vs .*", "", contrast)),
      TRUE      ~ "no change"
    ),
    sig_mdFDR_all6      = q_mdFDR_all6 <= alpha,
    sig_BH_planned_all4 = !is.na(q_BH_planned_all4) & q_BH_planned_all4 <= alpha
  ) %>%
  select(
    taxon, contrast, lfc, p,
    q_mdFDR_all6, q_BH_planned_all4,
    direction, sig_mdFDR_all6, sig_BH_planned_all4, diff
  )

# 4) Export full table (all contrasts/taxa)
write.csv(pw_sedfam_final, "pw_sedfam_with_mdFDR_and_planned_BH.csv", row.names = FALSE)

# sedimentht contain lfc>2.5 with asterick mark 
# 1) Read
tabsed <- readr::read_csv("sedfamht.csv", show_col_types = FALSE)

# 2) Keep/Order contrasts
contrasts <- c("NR vs ER","ET vs ER","NT vs NR","NT vs ET")
tabsed <- tabsed[, c("Family", contrasts)]

# 3) Build numeric LFC matrix and star overlay from the asterisked cells
lfcsed   <- as.matrix(apply(tabsed[contrasts], 2, function(x) as.numeric(sub("\\*", "", x))))
stars <- as.matrix(apply(tabsed[contrasts], 2, function(x) ifelse(grepl("\\*", x), "*", "")))
rownames(lfcsed) <- rownames(stars) <- tabsed$Family

# 4) Colors & symmetric breaks
pal <- colorRampPalette(rev(brewer.pal(11, "RdBu")))(100)
L <- max(abs(lfcsed), na.rm = TRUE); if(!is.finite(L) || L == 0) L <- 1
breaks <- seq(-L, L, length.out = 101)

# 5) Plot
pheatmap::pheatmap(
  lfcsed,
  color           = pal,
  breaks          = breaks,
  cluster_rows    = FALSE,
  cluster_cols    = FALSE,
  display_numbers = stars,
  number_color    = "black",
  fontsize_number = 10,
  fontsize_row    = 8,
  fontsize_col    = 10,
  na_col          = "grey90",
  border_color    = "black",
  angle_col       = 0,
  treeheight_col  = 0,
  main            = ""
)

#differential abundance water

# 1. Subset to Water
ps_wat <- subset_samples(ps_family, Compartment == "Water")

# 2. Run ANCOM-BC2 comparing waterbodies
res_wat <- ancombc2(
  data        = ps_wat,
  tax_level   = "Family",
  fix_formula = "Waterbody",
  group       = "Waterbody",
  p_adj_method= "BH",
  prv_cut     = 0.10,
  lib_cut     = 1000,
  s0_perc     = 0.05,
  pseudo_sens = TRUE,
  pairwise    = TRUE,
  trend       = FALSE
)

# Define compartment label
comp <- "Water"

# 3) Extract the pairwise table
pw_wat1 <- res_wat$res_pair

library(dplyr)
library(tidyr)
library(pheatmap)

#WaterbodyNiobrara Tributary_WaterbodyElkhorn Tributary
pw_wat2 <- pw_wat1 %>%
  select(
    taxon,
    
    # EXACT lfc columns
    `lfc_WaterbodyElkhorn Tributary`,
    `lfc_WaterbodyNiobrara River`,
    `lfc_WaterbodyNiobrara Tributary_WaterbodyElkhorn Tributary`,
    `lfc_WaterbodyNiobrara Tributary_WaterbodyNiobrara River`,
    
    # EXACT diff columns
    `diff_WaterbodyElkhorn Tributary`,
    `diff_WaterbodyNiobrara River`,
    `diff_WaterbodyNiobrara Tributary_WaterbodyElkhorn Tributary`,
    `diff_WaterbodyNiobrara Tributary_WaterbodyNiobrara River`,
    
    # EXACT p columns
    `p_WaterbodyElkhorn Tributary`,
    `p_WaterbodyNiobrara River`,
    `p_WaterbodyNiobrara Tributary_WaterbodyElkhorn Tributary`,
    `p_WaterbodyNiobrara Tributary_WaterbodyNiobrara River`,
    
    # EXACT q columns
    `q_WaterbodyElkhorn Tributary`,
    `q_WaterbodyNiobrara River`,
    `q_WaterbodyNiobrara Tributary_WaterbodyElkhorn Tributary`,
    `q_WaterbodyNiobrara Tributary_WaterbodyNiobrara River`
  ) %>%
  pivot_longer(
    cols = -taxon,
    names_to = c("metric", "contrast"),
    names_pattern = "(lfc|diff|p|q)_Waterbody(.+)"
  ) %>%
  pivot_wider(names_from = metric, values_from = value) %>%
  mutate(
    contrast = case_when(
      contrast == "Elkhorn Tributary" ~ "ET vs ER",
      contrast == "Niobrara River"     ~ "NR vs ER",
      contrast == "Niobrara Tributary_WaterbodyNiobrara River" ~ "NT vs NR",
      contrast == "Niobrara Tributary_WaterbodyElkhorn Tributary" ~ "NT vs ET",
      TRUE ~ contrast
    ))


# Keep original ANCOM-BC2 mdFDR q (over all 6 pairwise)
pw_watfam <- pw_wat2 %>%
  mutate(q_mdFDR_all6 = q)

# Compute BH across ONLY the 4 planned contrasts (all four together)
# ---- After you've created pw_funallwaterbodytrial ----
library(dplyr)

alpha <- 0.05
planned <- c("NR vs ER","ET vs ER","NT vs NR","NT vs ET")

rm()
q_planned_watfam <- pw_watfam %>%
  filter(contrast %in% planned) %>%
  mutate(q_BH_planned_all4 = p.adjust(p, method = "BH")) %>%
  select(taxon, contrast, q_BH_planned_all4)

# 3) Join planned q's back; build direction + significance flags
pw_watfam_final <- pw_watfam  %>%
  left_join(q_planned_watfam, by = c("taxon","contrast")) %>%
  mutate(
    direction = case_when(
      lfc >  0 ~ paste0(sub(" vs .*", "", contrast),  " > ",
                        sub("^.* vs ", "", contrast)),
      lfc <  0 ~ paste0(sub("^.* vs ", "", contrast), " > ",
                        sub(" vs .*", "", contrast)),
      TRUE      ~ "no change"
    ),
    sig_mdFDR_all6      = q_mdFDR_all6 <= alpha,
    sig_BH_planned_all4 = !is.na(q_BH_planned_all4) & q_BH_planned_all4 <= alpha
  ) %>%
  select(
    taxon, contrast, lfc, p,
    q_mdFDR_all6, q_BH_planned_all4,
    direction, sig_mdFDR_all6, sig_BH_planned_all4, diff
  )

# 4) Export full table (all contrasts/taxa)
write.csv(pw_watfam_final, "pw_watfam_with_mdFDR_and_planned_BH.csv", row.names = FALSE)









#watfamht contain lfc>3.5 with
#Read
tabwat <- readr::read_csv("watfamht.csv", show_col_types = FALSE)

# 2) Keep/Order contrasts
contrasts <- c("NR vs ER","ET vs ER","NT vs NR","NT vs ET")
tabwat <- tabwat[, c("Family", contrasts)]

# 3) Build numeric LFC matrix and star overlay from the asterisked cells
lfcwat   <- as.matrix(apply(tabwat[contrasts], 2, function(x) as.numeric(sub("\\*", "", x))))
stars <- as.matrix(apply(tabwat[contrasts], 2, function(x) ifelse(grepl("\\*", x), "*", "")))
rownames(lfcwat) <- rownames(stars) <- tabwat$Family

# 4) Colors & symmetric breaks
pal <- colorRampPalette(rev(brewer.pal(11, "RdBu")))(100)
L <- max(abs(lfcwat), na.rm = TRUE); if(!is.finite(L) || L == 0) L <- 1
breaks <- seq(-L, L, length.out = 101)

# 5) Plot
pheatmap::pheatmap(
  lfcwat,
  color           = pal,
  breaks          = breaks,
  cluster_rows    = FALSE,
  cluster_cols    = FALSE,
  display_numbers = stars,
  number_color    = "black",
  fontsize_number = 10,
  fontsize_row    = 8,
  fontsize_col    = 10,
  na_col          = "grey90",
  border_color    = "black",
  angle_col       = 0,
  treeheight_col  = 0,
  main            = ""
)
















####FAPROTAX analysis

library(phyloseq)
library(biomformat)
#export phyloseq to bioformat

library(phyloseq)
library(biomformat)

# 1) pull out your OTU × sample matrix
otu_fun  <- as(otu_table(Ritriclean), "matrix")
otu_fun  <- t(otu_fun)    # rows=observations (ASVs), cols=samples

write.csv(otu_fun,"otu_fun.csv")

# 2) pull out your tax_table as a data.frame
tax_fun   <- as.data.frame(tax_table(Ritriclean),
                           stringsAsFactors=FALSE)

write.csv(tax_fun,"tax_fun.csv")

otu_fun_tax <-read.csv("otu_fun_tax.txt")

#check faprotaxcode to see how i did the analysis

# 1) Load libraries
library(phyloseq)
library(ANCOMBC)
library(ggplot2)

fun_faprotax <- read.csv("fun_faprotax.csv",
                         row.names = 1,
                         check.names = FALSE)

# 3) Turn it into a phyloseq OTU table
otu_faprotax <- otu_table(as.matrix(fun_faprotax), taxa_are_rows = TRUE)
md

# 5) (Optional) Create a dummy tax_table so phyloseq will happily hold function names
#    Here we put the function name into a column called “Function”
tax_faprotax <- data.frame(Function = rownames(otu_faprotax),
                           row.names = rownames(otu_faprotax),
                           stringsAsFactors = FALSE)
ttab   <- tax_table(as.matrix(tax_faprotax))

# 6) Assemble your phyloseq object
ps_fun <- phyloseq(otu_faprotax, ttab, md)
sample_variables(ps_fun)  
rank_names(ps_fun)

ps_funfilt <- filter_taxa(ps_fun, function(x) sum(x) > 0, prune = TRUE)

# View all taxa (functional group names) retained after filtering
taxa_names(ps_funfilt)

#Differential abundance for compartments pooled using ANCOM-BC

# 9) Run ANCOM-BC2 on functional groups
res_funallwaterbody <- ancombc2(
  data        = ps_funfilt,
  tax_level   = "Function",         # must match your tax_table column name
  fix_formula = "Waterbody",        # variable you're testing
  group       = "Waterbody",        # for pairwise comparisons
  p_adj_method= "BH",
  s0_perc     = 0.05,
  pseudo_sens = TRUE,
  pairwise    = TRUE,
  trend       = FALSE
)


#Extract pairwise (mdFDR-controlled) table
pw_funallwaterbody <- res_funallwaterbody$res_pair

## 2) Tidy: keep the four contrasts; relabel; cast types
contrast_map <- c(
  "Elkhorn Tributary"                                   = "ET vs ER",
  "Niobrara River"                                      = "NR vs ER",
  "Niobrara Tributary_WaterbodyNiobrara River"          = "NT vs NR",
  "Niobrara Tributary_WaterbodyElkhorn Tributary"       = "NT vs ET"
)
contrast_order <- c("NR vs ER", "ET vs ER", "NT vs NR", "NT vs ET")

pw_funallwaterbodytrial <- pw_funallwaterbody %>%
  select(
    taxon,
    `lfc_WaterbodyElkhorn Tributary`,         `lfc_WaterbodyNiobrara River`,
    `lfc_WaterbodyNiobrara Tributary_WaterbodyElkhorn Tributary`,
    `lfc_WaterbodyNiobrara Tributary_WaterbodyNiobrara River`,
    `diff_WaterbodyElkhorn Tributary`,        `diff_WaterbodyNiobrara River`,
    `diff_WaterbodyNiobrara Tributary_WaterbodyElkhorn Tributary`,
    `diff_WaterbodyNiobrara Tributary_WaterbodyNiobrara River`,
    `p_WaterbodyElkhorn Tributary`,           `p_WaterbodyNiobrara River`,
    `p_WaterbodyNiobrara Tributary_WaterbodyElkhorn Tributary`,
    `p_WaterbodyNiobrara Tributary_WaterbodyNiobrara River`,
    `q_WaterbodyElkhorn Tributary`,           `q_WaterbodyNiobrara River`,
    `q_WaterbodyNiobrara Tributary_WaterbodyElkhorn Tributary`,
    `q_WaterbodyNiobrara Tributary_WaterbodyNiobrara River`
  ) %>%
  pivot_longer(
    -taxon,
    names_to = c("metric", "contrast_raw"),
    names_pattern = "(lfc|diff|p|q)_Waterbody(.+)",
    values_to = "value"
  ) %>%
  pivot_wider(names_from = metric, values_from = value) %>%
  mutate(
    lfc  = as.numeric(lfc),
    p    = as.numeric(p),
    q    = as.numeric(q),
    diff = as.logical(diff)
  ) %>%
  filter(contrast_raw %in% names(contrast_map)) %>%
  mutate(
    contrast = contrast_map[contrast_raw],
    contrast = factor(contrast, levels = contrast_order)
  ) %>%
  select(taxon, contrast, lfc, p, q, diff)

## Optional: export tidy pairwise table for thesis/supplement
write.csv(pw_funallwaterbodytrial, "DA_funallwaterbodytrial.csv", row.names = FALSE)


# Keep original ANCOM-BC2 mdFDR q (over all 6 pairwise)
pw_fun_all <- pw_funallwaterbodytrial %>%
  mutate(q_mdFDR_all6 = q)

# Compute BH across ONLY the 4 planned contrasts (all four together)
# ---- After you've created pw_funallwaterbodytrial ----
library(dplyr)

alpha <- 0.05
planned <- c("NR vs ER","ET vs ER","NT vs NR","NT vs ET")


q_planned_all <- pw_fun_all %>%
  filter(contrast %in% planned) %>%
  mutate(q_BH_planned_all4 = p.adjust(p, method = "BH")) %>%
  select(taxon, contrast, q_BH_planned_all4)

# 3) Join planned q's back; build direction + significance flags
pw_fun_final <- pw_fun_all %>%
  left_join(q_planned_all, by = c("taxon","contrast")) %>%
  mutate(
    direction = case_when(
      lfc >  0 ~ paste0(sub(" vs .*", "", contrast),  " > ",
                        sub("^.* vs ", "", contrast)),
      lfc <  0 ~ paste0(sub("^.* vs ", "", contrast), " > ",
                        sub(" vs .*", "", contrast)),
      TRUE      ~ "no change"
    ),
    sig_mdFDR_all6      = q_mdFDR_all6 <= alpha,
    sig_BH_planned_all4 = !is.na(q_BH_planned_all4) & q_BH_planned_all4 <= alpha
  ) %>%
  select(
    taxon, contrast, lfc, p,
    q_mdFDR_all6, q_BH_planned_all4,
    direction, sig_mdFDR_all6, sig_BH_planned_all4, diff
  )

# 4) Export full table (all contrasts/taxa)
write.csv(pw_fun_final, "pw_fun_with_mdFDR_and_planned_BH.csv", row.names = FALSE)


# Packages
library(readr)
library(dplyr)
library(pheatmap)
library(RColorBrewer)

# 1) Load the sig-only table created earlier (Taxon + 4 contrasts with LFC and * if sig)
tab_allwatfam <- read_csv("funallwatht_sigonly.csv", show_col_types = FALSE)

# 2) Keep/order columns
contrasts_allwatfam <- c("NR vs ER","ET vs ER","NT vs NR","NT vs ET")
tab_allwatfam <- tab_allwatfam[, c("Taxon", contrasts_allwatfam)]

# (optional) ensure character cells and trimmed strings
tab_allwatfam[contrasts_allwatfam] <- lapply(
  tab_allwatfam[contrasts_allwatfam],
  function(x) trimws(as.character(x))
)

# 3) Build numeric LFC matrix and star overlay
lfc_allwatfam <- as.matrix(sapply(
  tab_allwatfam[contrasts_allwatfam],
  function(x) as.numeric(sub("\\*", "", x))
))
stars_allwatfam <- as.matrix(sapply(
  tab_allwatfam[contrasts_allwatfam],
  function(x) ifelse(grepl("\\*", x), "*", "")
))

# Row names from Taxon (ensure uniqueness)
rn_allwatfam <- make.unique(as.character(tab_allwatfam$Taxon), sep = "_dup")
rownames(lfc_allwatfam)   <- rn_allwatfam
rownames(stars_allwatfam) <- rn_allwatfam

# 4) Palette + symmetric breaks around 0 (nice diverging scale)
pal_allwatfam <- colorRampPalette(rev(brewer.pal(11, "RdBu")))(100)
L_allwatfam <- max(abs(lfc_allwatfam), na.rm = TRUE); if(!is.finite(L_allwatfam) || L_allwatfam == 0) L_allwatfam <- 1
breaks_allwatfam <- seq(-L_allwatfam, L_allwatfam, length.out = 101)

# 5) Plot the heatmap (asterisks drawn on top of tiles)
ht_allwatfam <- pheatmap(
  lfc_allwatfam,
  color           = pal_allwatfam,
  breaks          = breaks_allwatfam,
  cluster_rows    = FALSE,
  cluster_cols    = FALSE,
  display_numbers = stars_allwatfam,  # shows the '*'
  number_color    = "black",
  fontsize_number = 10,
  fontsize_row    = 8,
  fontsize_col    = 10,
  na_col          = "grey90",
  border_color    = "black",
  angle_col       = 0,
  treeheight_col  = 0,
  main            = ""
)

# (optional) save as PNG
# png("allwatfam_heatmap.png", width = 2200, height = 1600, res = 250)
# print(ht_allwatfam)
# dev.off()




#FAPROTAX: Compartment wise

# Subset to Biofilm
ps_biofilmfun <- subset_samples(ps_funfilt, Compartment == "Biofilm")

tax_table(ps_funfilt)
md


# Run ANCOM-BC2 for biofilm
res_biofilm <- ancombc2(
  data          = ps_biofilmfun,tax_level   = "Function", 
  fix_formula   = "Waterbody",group = "Waterbody",
  p_adj_method  = "BH",
  s0_perc     = 0.05,
  pseudo_sens = TRUE,
  pairwise    = TRUE,
  trend       = FALSE
)

# 3) Extract the pairwise table
pw_funbiofilm <- res_biofilm$res_pair


pw_funbiofilmfilt <- pw_funbiofilm %>%
  select(
    taxon,
    
    # EXACT lfc columns
    `lfc_WaterbodyElkhorn Tributary`,
    `lfc_WaterbodyNiobrara River`,
    `lfc_WaterbodyNiobrara Tributary_WaterbodyElkhorn Tributary`,
    `lfc_WaterbodyNiobrara Tributary_WaterbodyNiobrara River`,
    
    # EXACT diff columns
    `diff_WaterbodyElkhorn Tributary`,
    `diff_WaterbodyNiobrara River`,
    `diff_WaterbodyNiobrara Tributary_WaterbodyElkhorn Tributary`,
    `diff_WaterbodyNiobrara Tributary_WaterbodyNiobrara River`,
    
    # EXACT p columns
    `p_WaterbodyElkhorn Tributary`,
    `p_WaterbodyNiobrara River`,
    `p_WaterbodyNiobrara Tributary_WaterbodyElkhorn Tributary`,
    `p_WaterbodyNiobrara Tributary_WaterbodyNiobrara River`,
    
    # EXACT q columns
    `q_WaterbodyElkhorn Tributary`,
    `q_WaterbodyNiobrara River`,
    `q_WaterbodyNiobrara Tributary_WaterbodyElkhorn Tributary`,
    `q_WaterbodyNiobrara Tributary_WaterbodyNiobrara River`
  ) %>%
  pivot_longer(
    cols = -taxon,
    names_to = c("metric", "contrast"),
    names_pattern = "(lfc|diff|p|q)_Waterbody(.+)"
  ) %>%
  pivot_wider(names_from = metric, values_from = value) %>%
  mutate(
    contrast = case_when(
      contrast == "Elkhorn Tributary" ~ "ET vs ER",
      contrast == "Niobrara River"     ~ "NR vs ER",
      contrast == "Niobrara Tributary_WaterbodyNiobrara River" ~ "NT vs NR",
      contrast == "Niobrara Tributary_WaterbodyElkhorn Tributary" ~ "NT vs ET",
      TRUE ~ contrast
    )
  )

length(unique(pw_funbiofilmfilt$taxon))
unique(pw_funbiofilmfilt$taxon)

#below csv table should be shown as table in theis and paper
#this DA table
write.csv(pw_funbiofilmfilt, "funbiofilmfilt.csv")

###Bio fun

# Keep original ANCOM-BC2 mdFDR q (over all 6 pairwise)
pw_fun_bio <- pw_funbiofilmfilt %>%
  mutate(q_mdFDR_all6 = q)

# Compute BH across ONLY the 4 planned contrasts (all four together)
# ---- After you've created pw_funallwaterbodytrial ----
library(dplyr)

alpha <- 0.05
planned <- c("NR vs ER","ET vs ER","NT vs NR","NT vs ET")


q_planned_biofun <- pw_fun_bio %>%
  filter(contrast %in% planned) %>%
  mutate(q_BH_planned_all4 = p.adjust(p, method = "BH")) %>%
  select(taxon, contrast, q_BH_planned_all4)

# 3) Join planned q's back; build direction + significance flags
pw_biofun_final <- pw_fun_bio %>%
  left_join(q_planned_biofun, by = c("taxon","contrast")) %>%
  mutate(
    direction = case_when(
      lfc >  0 ~ paste0(sub(" vs .*", "", contrast),  " > ",
                        sub("^.* vs ", "", contrast)),
      lfc <  0 ~ paste0(sub("^.* vs ", "", contrast), " > ",
                        sub(" vs .*", "", contrast)),
      TRUE      ~ "no change"
    ),
    sig_mdFDR_all6      = q_mdFDR_all6 <= alpha,
    sig_BH_planned_all4 = !is.na(q_BH_planned_all4) & q_BH_planned_all4 <= alpha
  ) %>%
  select(
    taxon, contrast, lfc, p,
    q_mdFDR_all6, q_BH_planned_all4,
    direction, sig_mdFDR_all6, sig_BH_planned_all4, diff
  )

# 4) Export full table (all contrasts/taxa)
write.csv(pw_biofun_final, "pw_biofun_with_mdFDR_and_planned_BH.csv", row.names = FALSE)



#it contain 16 unique taxon (function)


library(readr)
library(pheatmap)
library(RColorBrewer)

#biofilmfunht has asterick mark with lfc values
tabbiofun <- read_csv("biofilmfunht.csv", show_col_types = FALSE)

# 2) Keep/order columns (fix: use tabbiofun, not tab)
contrasts <- c("NR vs ER","ET vs ER","NT vs NR","NT vs ET")
tabbiofun <- tabbiofun[, c("Family", contrasts)]

# (optional) ensure character cells (avoid factor issues, trim)
tabbiofun[contrasts] <- lapply(tabbiofun[contrasts], function(x) trimws(as.character(x)))

# 3) Build numeric matrix and stars overlay
lfcbiofun <- as.matrix(sapply(tabbiofun[contrasts], function(x) as.numeric(sub("\\*", "", x))))
stars     <- as.matrix(sapply(tabbiofun[contrasts], function(x) ifelse(grepl("\\*", x), "*", "")))

# rownames (ensure uniqueness)
rn <- make.unique(as.character(tabbiofun$Family), sep = "_dup")
rownames(lfcbiofun) <- rn
rownames(stars)     <- rn

# 4) Palette + symmetric breaks
pal <- colorRampPalette(rev(brewer.pal(11, "RdBu")))(100)
L <- max(abs(lfcbiofun), na.rm = TRUE); if(!is.finite(L) || L == 0) L <- 1
breaks <- seq(-L, L, length.out = 101)

# 5) Plot with asterisks rendered on top of tiles
biofun<-pheatmap(
  lfcbiofun,
  color           = pal,
  breaks          = breaks,
  cluster_rows    = FALSE,
  cluster_cols    = FALSE,
  display_numbers = stars,     # <- this draws the '*'
  number_color    = "black",
  fontsize_number = 10,
  fontsize_row    = 8,
  fontsize_col    = 10,
  na_col          = "grey90",
  border_color    = "black",
  angle_col       = 0,
  treeheight_col  = 0,
  main            = ""
)

# FAPROTAX sediment
# Subset to Sediment

ps_sedimentfun <- subset_samples(ps_funfilt, Compartment == "Sediment")

# Ensure Waterbody is a factor and set reference order
sample_data(ps_sedimentfun)$Waterbody <- factor(
  sample_data(ps_sedimentfun)$Waterbody,
  levels = c("Elkhorn River", 
             "Elkhorn Tributary", 
             "Niobrara River", 
             "Niobrara Tributary")
)

# Run ANCOM-BC2
res_sediment <- ancombc2(
  data          = ps_sedimentfun,
  tax_level     = "Function", 
  fix_formula   = "Waterbody",
  group         = "Waterbody",
  p_adj_method  = "none",
  s0_perc       = 0.05,
  pseudo_sens   = TRUE,
  pairwise      = TRUE,
  trend         = FALSE)



# 3) Extract the pairwise table
pw_funsediment <- res_sediment$res_pair

write.csv(pw_funsediment,"pw_funsediment.csv")

#nn

library(dplyr)
library(tidyr)

pw_funsedimentfiltE <- pw_funsediment %>%
  select(
    taxon,
    
    # EXACT lfc columns
    `lfc_WaterbodyElkhorn Tributary`,
    `lfc_WaterbodyNiobrara River`,
    `lfc_WaterbodyNiobrara Tributary_WaterbodyElkhorn Tributary`,
    `lfc_WaterbodyNiobrara Tributary_WaterbodyNiobrara River`,
    
    # EXACT diff columns
    `diff_WaterbodyElkhorn Tributary`,
    `diff_WaterbodyNiobrara River`,
    `diff_WaterbodyNiobrara Tributary_WaterbodyElkhorn Tributary`,
    `diff_WaterbodyNiobrara Tributary_WaterbodyNiobrara River`,
    
    # EXACT p columns
    `p_WaterbodyElkhorn Tributary`,
    `p_WaterbodyNiobrara River`,
    `p_WaterbodyNiobrara Tributary_WaterbodyElkhorn Tributary`,
    `p_WaterbodyNiobrara Tributary_WaterbodyNiobrara River`,
    
    # EXACT q columns
    `q_WaterbodyElkhorn Tributary`,
    `q_WaterbodyNiobrara River`,
    `q_WaterbodyNiobrara Tributary_WaterbodyElkhorn Tributary`,
    `q_WaterbodyNiobrara Tributary_WaterbodyNiobrara River`
  ) %>%
  pivot_longer(
    cols = -taxon,
    names_to = c("metric", "contrast"),
    names_pattern = "(lfc|diff|p|q)_Waterbody(.+)"
  ) %>%
  pivot_wider(names_from = metric, values_from = value) %>%
  mutate(
    contrast = case_when(
      contrast == "Elkhorn Tributary" ~ "ET vs ER",
      contrast == "Niobrara River"     ~ "NR vs ER",
      contrast == "Niobrara Tributary_WaterbodyNiobrara River" ~ "NT vs NR",
      contrast == "Niobrara Tributary_WaterbodyElkhorn Tributary" ~ "NT vs ET",
      TRUE ~ contrast
    )
  )


write.csv(pw_funsedimentfiltE, "pw_funsedimentfiltE.csv")

# Keep original ANCOM-BC2 mdFDR q (over all 6 pairwise)
pw_fun_sed <- pw_funsedimentfiltE %>%
  mutate(q_mdFDR_all6 = q)

# Compute BH across ONLY the 4 planned contrasts (all four together)
# ---- After you've created pw_funallwaterbodytrial ----
library(dplyr)

alpha <- 0.05
planned <- c("NR vs ER","ET vs ER","NT vs NR","NT vs ET")


q_planned_sedfun <- pw_fun_sed %>%
  filter(contrast %in% planned) %>%
  mutate(q_BH_planned_all4 = p.adjust(p, method = "BH")) %>%
  select(taxon, contrast, q_BH_planned_all4)

# 3) Join planned q's back; build direction + significance flags
pw_sedfun_final <- pw_fun_sed %>%
  left_join(q_planned_sedfun, by = c("taxon","contrast")) %>%
  mutate(
    direction = case_when(
      lfc >  0 ~ paste0(sub(" vs .*", "", contrast),  " > ",
                        sub("^.* vs ", "", contrast)),
      lfc <  0 ~ paste0(sub("^.* vs ", "", contrast), " > ",
                        sub(" vs .*", "", contrast)),
      TRUE      ~ "no change"
    ),
    sig_mdFDR_all6      = q_mdFDR_all6 <= alpha,
    sig_BH_planned_all4 = !is.na(q_BH_planned_all4) & q_BH_planned_all4 <= alpha
  ) %>%
  select(
    taxon, contrast, lfc, p,
    q_mdFDR_all6, q_BH_planned_all4,
    direction, sig_mdFDR_all6, sig_BH_planned_all4, diff
  )

# 4) Export full table (all contrasts/taxa)
write.csv(pw_sedfun_final, "pw_sedfun_with_mdFDR_and_planned_BH.csv", row.names = FALSE)


#27 sig functions

# sedimentfunht has asterick mark with lfc values
# 1) Read
tabsedfun <- read_csv("sedhttableN.csv", show_col_types = FALSE)

# 2) Keep/order columns (fix: use tabbiofun, not tab)
contrasts <- c("NR vs ER","ET vs ER","NT vs NR","NT vs ET")
tabsedfun <- tabsedfun[, c("Family", contrasts)]

# (optional) ensure character cells (avoid factor issues, trim)
tabsedfun[contrasts] <- lapply(tabsedfun[contrasts], function(x) trimws(as.character(x)))

# 3) Build numeric matrix and stars overlay
lfcsedfun <- as.matrix(sapply(tabsedfun[contrasts], function(x) as.numeric(sub("\\*", "", x))))
stars     <- as.matrix(sapply(tabsedfun[contrasts], function(x) ifelse(grepl("\\*", x), "*", "")))

# rownames (ensure uniqueness)
rn <- make.unique(as.character(tabsedfun$Family), sep = "_dup")
rownames(lfcsedfun) <- rn
rownames(stars)     <- rn

# 4) Palette + symmetric breaks
pal <- colorRampPalette(rev(brewer.pal(11, "RdBu")))(100)
L <- max(abs(lfcsedfun), na.rm = TRUE); if(!is.finite(L) || L == 0) L <- 1
breaks <- seq(-L, L, length.out = 101)

# 5) Plot with asterisks rendered on top of tiles
sedfun<-pheatmap(
  lfcsedfun,
  color           = pal,
  breaks          = breaks,
  cluster_rows    = FALSE,
  cluster_cols    = FALSE,
  display_numbers = stars,     # <- this draws the '*'
  number_color    = "black",
  fontsize_number = 10,
  fontsize_row    = 8,
  fontsize_col    = 10,
  na_col          = "grey90",
  border_color    = "black",
  angle_col       = 0,
  treeheight_col  = 0,
  main            = ""
)

#FAPROTAX for Water
# Subset to water
ps_waterfun <- subset_samples(ps_funfilt, Compartment == "Water")

# Run ANCOM-BC2 for biofilm
res_water <- ancombc2(
  data          = ps_waterfun,tax_level   = "Function", 
  fix_formula   = "Waterbody",group = "Waterbody",
  p_adj_method  = "BH",
  s0_perc     = 0.05,
  pseudo_sens = TRUE,
  pairwise    = TRUE,
  trend       = FALSE
)

# 3) Extract the pairwise table
pw_funwater <- res_water$res_pair

pw_funwaterfiltdiff <- pw_funwater %>%
  select(
    taxon,
    
    # EXACT lfc columns
    `lfc_WaterbodyElkhorn Tributary`,
    `lfc_WaterbodyNiobrara River`,
    `lfc_WaterbodyNiobrara Tributary_WaterbodyElkhorn Tributary`,
    `lfc_WaterbodyNiobrara Tributary_WaterbodyNiobrara River`,
    
    # EXACT diff columns
    `diff_WaterbodyElkhorn Tributary`,
    `diff_WaterbodyNiobrara River`,
    `diff_WaterbodyNiobrara Tributary_WaterbodyElkhorn Tributary`,
    `diff_WaterbodyNiobrara Tributary_WaterbodyNiobrara River`,
    
    # EXACT p columns
    `p_WaterbodyElkhorn Tributary`,
    `p_WaterbodyNiobrara River`,
    `p_WaterbodyNiobrara Tributary_WaterbodyElkhorn Tributary`,
    `p_WaterbodyNiobrara Tributary_WaterbodyNiobrara River`,
    
    # EXACT q columns
    `q_WaterbodyElkhorn Tributary`,
    `q_WaterbodyNiobrara River`,
    `q_WaterbodyNiobrara Tributary_WaterbodyElkhorn Tributary`,
    `q_WaterbodyNiobrara Tributary_WaterbodyNiobrara River`
  ) %>%
  pivot_longer(
    cols = -taxon,
    names_to = c("metric", "contrast"),
    names_pattern = "(lfc|diff|p|q)_Waterbody(.+)"
  ) %>%
  pivot_wider(names_from = metric, values_from = value) %>% 
  mutate(
    contrast = case_when(
      contrast == "Elkhorn Tributary" ~ "ET vs ER",
      contrast == "Niobrara River"     ~ "NR vs ER",
      contrast == "Niobrara Tributary_WaterbodyNiobrara River" ~ "NT vs NR",
      contrast == "Niobrara Tributary_WaterbodyElkhorn Tributary" ~ "NT vs ET",
      TRUE ~ contrast
    )
  )

write.csv(pw_funwaterfilt,"pw_funwaterfilt.csv")

# Keep original ANCOM-BC2 mdFDR q (over all 6 pairwise)
pw_fun_wat <- pw_funwaterfiltdiff %>%
  mutate(q_mdFDR_all6 = q)

# Compute BH across ONLY the 4 planned contrasts (all four together)
# ---- After you've created pw_funallwaterbodytrial ----
library(dplyr)

alpha <- 0.05
planned <- c("NR vs ER","ET vs ER","NT vs NR","NT vs ET")


q_planned_watfun <- pw_fun_wat %>%
  filter(contrast %in% planned) %>%
  mutate(q_BH_planned_all4 = p.adjust(p, method = "BH")) %>%
  select(taxon, contrast, q_BH_planned_all4)

rm(pw_wat_final)

# 3) Join planned q's back; build direction + significance flags
pw_watfun_final <- pw_fun_wat %>%
  left_join(q_planned_watfun, by = c("taxon","contrast")) %>%
  mutate(
    direction = case_when(
      lfc >  0 ~ paste0(sub(" vs .*", "", contrast),  " > ",
                        sub("^.* vs ", "", contrast)),
      lfc <  0 ~ paste0(sub("^.* vs ", "", contrast), " > ",
                        sub(" vs .*", "", contrast)),
      TRUE      ~ "no change"
    ),
    sig_mdFDR_all6      = q_mdFDR_all6 <= alpha,
    sig_BH_planned_all4 = !is.na(q_BH_planned_all4) & q_BH_planned_all4 <= alpha
  ) %>%
  select(
    taxon, contrast, lfc, p,
    q_mdFDR_all6, q_BH_planned_all4,
    direction, sig_mdFDR_all6, sig_BH_planned_all4, diff
  )

# 4) Export full table (all contrasts/taxa)
write.csv(pw_watfun_final, "pw_watfun_with_mdFDR_and_planned_BH.csv", row.names = FALSE)


##

# 1) Read
tabwatfun <- read_csv("waterfunht.csv", show_col_types = FALSE)

# 2) Keep/order columns (fix: use tabbiofun, not tab)
contrasts <- c("NR vs ER","ET vs ER","NT vs NR","NT vs ET")
tabwatfun <- tabwatfun[, c("Family", contrasts)]

# (optional) ensure character cells (avoid factor issues, trim)
tabwatfun[contrasts] <- lapply(tabwatfun[contrasts], function(x) trimws(as.character(x)))

# 3) Build numeric matrix and stars overlay
lfcwatfun <- as.matrix(sapply(tabwatfun[contrasts], function(x) as.numeric(sub("\\*", "", x))))
stars     <- as.matrix(sapply(tabwatfun[contrasts], function(x) ifelse(grepl("\\*", x), "*", "")))

# rownames (ensure uniqueness)
rn <- make.unique(as.character(tabwatfun$Family), sep = "_dup")
rownames(lfcwatfun) <- rn
rownames(stars)     <- rn

# 4) Palette + symmetric breaks
pal <- colorRampPalette(rev(brewer.pal(11, "RdBu")))(100)
L <- max(abs(lfcwatfun), na.rm = TRUE); if(!is.finite(L) || L == 0) L <- 1
breaks <- seq(-L, L, length.out = 101)

# 5) Plot with asterisks rendered on top of tiles
watfun<-pheatmap(
  lfcwatfun,
  color           = pal,
  breaks          = breaks,
  cluster_rows    = FALSE,
  cluster_cols    = FALSE,
  display_numbers = stars,     # <- this draws the '*'
  number_color    = "black",
  fontsize_number = 10,
  fontsize_row    = 8,
  fontsize_col    = 10,
  na_col          = "grey90",
  border_color    = "black",
  angle_col       = 0,
  treeheight_col  = 0,
  main            = ""
)


