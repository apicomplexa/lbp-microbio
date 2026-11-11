#' Read the KO -> pathway table produced by `construct_path2keg_map.py`.
#' All columns are read as character so that IDs such as "00010" keep their leading zeros.
read_ko_pathway_table <- function(path) {
  utils::read.delim(path, colClasses = "character", check.names = FALSE, quote = "")
}

#' Split a long KO -> pathway table into a named list: pathway ID -> character vector of KO IDs.
#'
#' @param ko_pathway data.frame with at least the columns `ko_col` and `pathway_col`, one row per (KO, pathway).
#' @param ko_col,pathway_col names of the KO ID and pathway ID columns.
ko_pathway_to_list <- function(ko_pathway, ko_col = "KO ID", pathway_col = "Pathway ID") {
  missing_cols <- setdiff(c(ko_col, pathway_col), colnames(ko_pathway))
  if (length(missing_cols) > 0) {
    stop("ko_pathway lacks required column(s): ", paste(missing_cols, collapse = ", "))
  }
  kos <- sub("^ko:", "", as.character(ko_pathway[[ko_col]]))
  lapply(split(kos, as.character(ko_pathway[[pathway_col]])), unique)
}

#' Upper-half mean aggregation of KO abundances into pathway abundances.
#'
#' For every pathway and sample, the KOs of the pathway are ranked by abundance in that sample,
#' and the mean of the top half (ceiling(n / 2) KOs) is taken. Compared with the plain sum/mean it
#' is robust to the long tail of rarely present KOs, and compared with the median it
#' does not collapse to zero for pathways where fewer than half of the KOs are present.
#'
#' Only KOs present in `ko_tab` count towards n: PICRUSt2 drops KOs that are not predicted in any ASV.
#'
#' @param ko_tab numeric matrix/data.frame, KOs in rows ("ko:K00001" or "K00001"), samples in columns.
#' @param ko_pathway data.frame with one row per (KO, pathway) pair and at least the columns `ko_col` and
#'   `pathway_col`, e.g. the output of `read_ko_pathway_table()`. Extra columns are ignored.
#' @param ko_col,pathway_col names of the KO ID and pathway ID columns in `ko_pathway`.
#' @param min_kos pathways with fewer KOs found in `ko_tab` are dropped.
#' @return matrix, pathways in rows and samples in columns, with attr "n_kos" holding KOs found per pathway.
uhm_aggregate <- function(ko_tab, ko_pathway, ko_col = "KO ID", pathway_col = "Pathway ID", min_kos = 3) {
  ko_mat <- as.matrix(ko_tab)
  rownames(ko_mat) <- sub("^ko:", "", rownames(ko_mat))

  pathway_map <- ko_pathway_to_list(ko_pathway, ko_col, pathway_col)
  pathway_map <- lapply(pathway_map, intersect, rownames(ko_mat))
  n_kos <- lengths(pathway_map)
  pathway_map <- pathway_map[n_kos >= min_kos]

  res <- t(vapply(
    pathway_map,
    \(kos) {
      sub_mat <- ko_mat[kos, , drop = FALSE]
      k <- ceiling(nrow(sub_mat) / 2)
      apply(sub_mat, 2, \(x) mean(sort(x, decreasing = TRUE)[seq_len(k)]))
    },
    numeric(ncol(ko_mat))
  ))
  colnames(res) <- colnames(ko_mat)
  attr(res, "n_kos") <- n_kos[names(pathway_map)]
  res
}
