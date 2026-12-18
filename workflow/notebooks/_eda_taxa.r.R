# %%
setwd(rprojroot::find_root("pixi.toml"))
params <- list(
    ps_raw = "data/temp/ps_raw.rds",
    ps_asv = ""
)

# %%
set.seed(8092003)

# %%
library(phyloseq)
library(dplyr)
library(microbiome)

# %%
ps_raw <- readRDS(params$ps_raw)
ps_core <- microbiome::core(
    ps_raw,
    detection = 1,
    prevalence = 0.05
)
meta <- data.frame(sample_data(ps_raw))

# %%
source("workflow/scripts/asv_vst_normalization.R")

# %%
vst_res <- vst_normalization(ps_core)
ps_core_vst <- vst_res$ps_vst
euc_dist_core <- vst_res$euclidean_dist

# %%
microbiome::summarize_phyloseq(ps_raw)
ntaxa(ps_raw)
ps_raw

# %%
microbiome::summarize_phyloseq(ps_core)
ntaxa(ps_core)
ps_core

# %%
table(meta$batch, meta$lpb_tertile)

# %%
predictors <- c(
    "lpb_tertile",
    "batch",
    # 'd_age_hc',
    "d_sex"
)
predictors <- predictors[meta[predictors] |> sapply(function(x) length(unique(x))) > 1]
rhs <- paste(predictors, collapse = " + ")
rhs

# %% [markdown]
# # Taxa overview

# %%
source("workflow/scripts/plots/dendrogram.R")

# %%
options(repr.plot.width = 10, repr.plot.height = 8
)
plot_dendrogram(
    euc_dist_core, ps_core,
    "LBP tertile" = lpb_tertile, Sex = d_sex, Batch = batch,
    taxa_rank = "genus", n_taxa = 30
)

# %% [markdown]
# # Beta diversity

# %% [markdown]
# ## Ordination
#
# Primary coordinates analysis (PCoA) on euclidean coordinate space. Ellipses - 1-SD interval (for bivar normal distr)

# %%
source("workflow/scripts/plots/pcoa.R")

# %% [markdown]
# ## ASV-level

# %%
options(repr.plot.width = 8, repr.plot.height = 8)
ord_res <- plot_pcoa(ps_core_vst, euc_dist_core,
    lpb_tertile,
    legend_title="LPB tertile")
pcoa <- ord_res$pcoa

# %% [markdown]
# Interesting that PCoA results of High and Low looks similar. Maybe test  normal LBP vs marginal LBP tertile

# %%
scores <- as.data.frame(pcoa$points)
d2 <- mahalanobis(
    scores,
    colMeans(scores),
    cov(scores)
)
outliers <- which(
    d2 > qchisq(0.975, df = 2)
)

# %%
if (length(names(outliers)) == 0) {
    "There is no outlier samples"
} else {
    names(outliers)
}

# %% [markdown]
# ### Stat

# %% [markdown]
# Test geterogenety of beta-diversity distributions with `vegan::betadisper`

# %%
library(vegan)


# %%
lbp_beta <- betadisper(euc_dist_core, sample_data(ps_core_vst)$lpb_tertile)
lbp_beta$group.distances |> t()

# %% [markdown]
# Average distanses from sample to centers of the groups kindly the same (that likely proofs by same size of the ordination ellipses)
#
# significance tested by `vegan::anova`

# %%
anova(lbp_beta, by='margin')

# %% [markdown]
# So LBP tertile sets samples have heterogeneous dispersions, which means I cannot truly trust permanova test on whole set. But amount of samples are the same for depression and control sets. So premanova still valid choice

# %% [markdown]
# Use permutation analysis for difference (permanova) with `vegan::adonis2`

# %%
set.seed(08092003)
form_string <- paste("euc_dist_core", "~", rhs)
f <- as.formula(form_string)
(dc_pmnv <- adonis2(f, meta, by = "margin", permutations = how(nperm = 9999)))

# %%
meta$is_lbp_normal <- meta$lpb_tertile == "Средний ЛПБ"
(dc_pmnv <- adonis2(euc_dist_core ~ is_lbp_normal + d_sex, meta, by = "margin", permutations = how(nperm = 9999)))

# %% [markdown]
# ## Genus level

# %% [markdown]
# Firstly aggregate up to genus level

# %%
ps_core_genus <- tax_glom(ps_core, taxrank = "genus")
ps_core_genus

# %%
vst_core_genus <- vst_normalization(ps_core_genus)
ps_core_genus_vst <- vst_core_genus$ps_vst
euc_dist_core_genus <- vst_core_genus$euclidean_dist

# %%
ntaxa(ps_core_genus)

# %%
ord_res <- plot_pcoa(ps_core_genus_vst, euc_dist_core_genus, lpb_tertile)

# %% [markdown]
# ### Stats

# %%
dc_beta_genus <- betadisper(euc_dist_core_genus, sample_data(ps_core_genus_vst)$lpb_tertile)
dc_beta_genus$group.distances |> t()
anova(dc_beta_genus, by='margin')

# %%
set.seed(08092003)
form_string <- paste("euc_dist_core_genus", "~", rhs)
f <- as.formula(form_string)
adonis2(f, meta, by = 'margin', permutations = how(blocks = meta$batch, nperm = 9999))


# %%
(dc_pmnv <- adonis2(
    euc_dist_core_genus ~ lbp_half + d_sex + hcd_bmi + Host_age,
    meta,
    by = "margin",
    permutations = how(blocks = meta$batch, nperm = 9999)))

# %% [markdown]
# # Alpha

# %%
source('workflow/scripts/plots/alpha_violins.R')

# %% [markdown]
# ## ASV level

# %%
ps_core_no_zero_taxa <- prune_taxa(taxa_sums(ps_core) > 0, ps_core)
alpha <- estimate_richness(ps_core_no_zero_taxa, measures = c("Shannon", "Simpson", "Chao1"))
plot_alpha_violins(cbind(sample_data(ps_core), alpha), "lpb_tertile",  c("Shannon", "Simpson", "Chao1"))

# %% [markdown]
# ## Genus level

# %%
alpha <- estimate_richness(ps_core_genus, measures = c("Shannon", "Simpson", "Chao1"))
plot_alpha_violins(cbind(sample_data(ps_core_genus), alpha), 'lpb_tertile', c("Shannon", "Simpson", "Chao1"))

# %% [markdown]
# ## Hill numbers

# %%
source("workflow/scripts/plots/hill_curves.R")
options(repr.plot.width = 6, repr.plot.height = 5)
hill_res <- plot_hill_curves(
    ps_core,
    lpb_tertile,
    legend_title = "Depression vs. Control",
    q=seq(0, 5, by=0.25),
    summary=T,
    log_y=T
)


# %% [markdown]
# # Retest these results using CLR normalization and Bray-Curtis distances

# %%
library(vegan)
library(phyloseq)
library(microbiome)

# %%
set.seed(08092003)
ps_core_rare <- rarefy_even_depth(ps_core, rngseed = 08092003)

# %%
bray_dist_core <- phyloseq::distance(ps_core_rare, method = "bray")

# %%
options(repr.plot.width = 13, repr.plot.height = 13)
plot_dendrogram(
    bray_dist_core, ps_core_rare,
    lpb_tertile, d_sex, batch,
    taxa_rank = "genus", n_taxa = 15
)

# %%
options(repr.plot.width = 8, repr.plot.height = 8)
plot_pcoa(ps_core_rare, bray_dist_core, lpb_tertile, legend_title="Depression vs. Control")

# %%
dc_beta_bray <- betadisper(bray_dist_core, sample_data(ps_core_rare)$lpb_tertile)
dc_beta_bray$group.distances |> t()

anova(dc_beta_bray, by='margin')

set.seed(08092003)
form_string <- paste("bray_dist_core", "~", rhs)
f <- as.formula(form_string)
adonis2(f, meta, by = 'margin', permutations = 999)
