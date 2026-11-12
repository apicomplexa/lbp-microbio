suppressMessages(library(phyloseq))
suppressMessages(library(microbiome))

source("workflow/scripts/ko_to_pathways.R")

# -- helpers --

#' Replace the original Russian `lpb_tertile` column with English `lbp_tertile` / `lbp_normal` factors.
recode_sample_data <- function(sdata, labels, reference) {
  labels <- unlist(labels)
  levels_found <- unique(as.character(sdata$lpb_tertile))
  unknown <- setdiff(levels_found, names(labels))
  if (length(unknown) > 0) {
    stop("lpb_tertile level(s) missing from params$lbp_labels: ", paste(unknown, collapse = ", "))
  }
  if (!reference %in% labels) {
    stop("lbp_reference '", reference, "' is not among the lbp_labels values: ", paste(labels, collapse = ", "))
  }

  lbp <- unname(labels[as.character(sdata$lpb_tertile)])
  # Low / Normal / High in that order, whatever the order of the params
  tertile_levels <- unname(labels[c("Низкий ЛПБ", "Средний ЛПБ", "Высокий ЛПБ")])
  sdata$lbp_tertile <- factor(lbp, levels = tertile_levels)
  sdata$lbp_normal <- factor(
    ifelse(lbp == reference, reference, paste("Abnormal", "LBP")),
    levels = c(reference, "Abnormal LBP")
  )
  sdata$lpb_tertile <- NULL
  sdata$d_sex <- factor(sdata$d_sex)
  sdata$batch <- factor(sdata$batch)
  sdata
}

#' Name unclassified genera after the lowest known higher rank ("Unclassified Lachnospiraceae").
label_unclassified_genus <- function(ps) {
  tax <- as.data.frame(tax_table(ps), stringsAsFactors = FALSE)
  higher <- intersect(c("family", "order", "class", "phylum", "domain"), colnames(tax))
  for (i in which(is.na(tax$genus))) {
    known <- higher[!is.na(unlist(tax[i, higher]))]
    tax$genus[i] <- if (length(known) > 0) paste("Unclassified", tax[i, known[1]]) else "Unclassified"
  }
  tax_table(ps) <- tax_table(as.matrix(tax))
  ps
}

read_picrust_table <- function(path) {
  gzfile(path) |> read.table(sep = "\t", header = TRUE, row.names = 1)
}

#' Table of annotations for `ids`, taken from `meta[[from]]` columns (renamed to the names of `from`).
annotate <- function(ids, meta, key, from) {
  hit <- meta[match(ids, meta[[key]]), unname(from), drop = FALSE]
  colnames(hit) <- names(from)
  rownames(hit) <- ids
  as.matrix(hit)
}

# -- build --

ps_raw <- readRDS(snakemake@input$ps_raw)
sdata <- data.frame(sample_data(ps_raw), check.names = FALSE) |>
  recode_sample_data(snakemake@params$lbp_labels, snakemake@params$lbp_reference)
sdata <- sample_data(sdata)

ps_asv <- microbiome::core(
  ps_raw,
  detection = snakemake@params$core_detection,
  prevalence = snakemake@params$core_prevalence
)
sample_data(ps_asv) <- sdata

ps_genus <- tax_glom(ps_asv, taxrank = "genus", NArm = FALSE) |> label_unclassified_genus()
taxa_names(ps_genus) <- tax_table(ps_genus)[, "genus"] |> as.character() |> make.unique()

ko_tab <- read_picrust_table(snakemake@input$ko)
rownames(ko_tab) <- sub("^ko:", "", rownames(ko_tab))
ko_meta <- read_ko_pathway_table(snakemake@input$ko_meta)
ko_tax <- annotate(rownames(ko_tab), ko_meta, "KO ID", c(Symbol = "Gene symbol", Name = "KO name"))
ps_ko <- phyloseq(otu_table(as.matrix(ko_tab), TRUE), tax_table(ko_tax), sdata)

metacyc_tab <- read_picrust_table(snakemake@input$metacyc)
ps_metacyc <- phyloseq(otu_table(as.matrix(metacyc_tab), TRUE), sdata)

# Taxa of ps_kegg are pathways (one row each), so tax_table is Category -> Subcategory -> Pathway.
# A KO can belong to several pathways, so KO cannot be a tax_table level here.
ko_pathway <- read_ko_pathway_table(snakemake@input$ko_pathway)
kegg_meta <- read_ko_pathway_table(snakemake@input$kegg_meta)
kegg_uhm <- uhm_aggregate(ko_tab, ko_pathway)
kegg_tax <- annotate(
  rownames(kegg_uhm),
  kegg_meta,
  "Pathway ID",
  c(Category = "Category name", Subcategory = "Subcategory name", Pathway = "Pathway name")
)
ps_kegg <- phyloseq(otu_table(kegg_uhm, TRUE), tax_table(kegg_tax), sdata)
keep <- !tax_table(ps_kegg)[, "Category"] %in% snakemake@params$kegg_exclude_categories
ps_kegg <- prune_taxa(keep, ps_kegg)

saveRDS(ps_asv, snakemake@output$ps_asv)
saveRDS(ps_genus, snakemake@output$ps_genus)
saveRDS(ps_ko, snakemake@output$ps_ko)
saveRDS(ps_metacyc, snakemake@output$ps_metacyc)
saveRDS(ps_kegg, snakemake@output$ps_kegg)
