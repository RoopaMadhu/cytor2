#' Compute metagenes from pseudobulked expression and optionally save key artifacts
#'
#' Saves (if out_dir is provided):
#'  - udv (weighted PCA output)            -> pca_udv.rds
#'  - cormat (gene-gene correlation)       -> cormat.rds
#'  - hclust_obj (hierarchical clustering) -> hclust.rds
#'  - mgenes (metagene-gene mapping)       -> metagenes.csv
#'
#' By default, this function only writes outputs to files and returns TRUE invisibly.
#' Set return_results = TRUE to also return objects to the caller.
#'
#' @param counts Gene x cell/spot count matrix.
#' @param metadata Per-cell metadata aligned to columns of counts.
#' @param group_vars Metadata column names to pseudobulk by.
#' @param npcs Number of PCs for weighted_pca.
#' @param cor_method Correlation method for loadings correlation.
#' @param max_size Max genes per metagene group.
#' @param init_k Initial cutree k passed to split_dendrogram.
#' @param out_dir If not NULL, artifacts are saved here.
#' @param return_results If TRUE, return a list of results; otherwise return TRUE invisibly.
#' @return If return_results=TRUE, a list with (udv, cormat, hclust, mgenes, res, res_genes);
#' otherwise TRUE (invisible).
#' @export
compute_metagenes <- function(
  counts,
  metadata,
  group_vars = c("SampleID", "seurat_clusters"),
  npcs = 20,
  cor_method = "pearson",
  max_size = 20,
  init_k = 200,
  out_dir = NULL,
  return_results = FALSE
) {
  pb <- presto::collapse_counts(counts, metadata, group_vars)
  pb$logcpx <- singlecellmethods::normalizeData(pb$counts_mat)

  genes_spatial <- rownames(counts)
  udv <- singlecellmethods::weighted_pca(pb$logcpx, npc = npcs, genes_use = genes_spatial)

  cormat <- stats::cor(t(scale(udv$loadings)), method = cor_method)
  hclust_obj <- stats::hclust(stats::as.dist(-cormat))

  res <- split_dendrogram(hclust_obj, udv$loadings, max_size = max_size, init_k = init_k)

  res_genes <- purrr::map(res, function(i) rownames(udv$loadings)[i])
  res_genes <- purrr::map(res_genes, sort)

  strings <- paste0("metagene", seq_along(res_genes))
  names(res_genes) <- toupper(strings)

  mgenes <- res_genes %>%
    purrr::map(data.frame) %>%
    dplyr::bind_rows(.id = "metagene")
  colnames(mgenes) <- c("metagene", "gene")

  if (!is.null(out_dir)) {
    fs::dir_create(out_dir, recurse = TRUE)

    saveRDS(udv,        file.path(out_dir, "pca_udv.rds"))
    saveRDS(cormat,     file.path(out_dir, "cormat.rds"))
    saveRDS(hclust_obj, file.path(out_dir, "hclust.rds"))

    data.table::fwrite(
      data.table::as.data.table(mgenes),
      file.path(out_dir, "metagenes.csv")
    )
  }

  if (isTRUE(return_results)) {
    return(list(
      udv = udv,
      cormat = cormat,
      hclust = hclust_obj,
      mgenes = mgenes,
      res = res,
      res_genes = res_genes
    ))
  }

  invisible(TRUE)
}

#' Split a dendrogram into groups no larger than max_size
#'
#' Given a hclust object and the underlying data (rows correspond to leaves),
#' this function first cuts the tree into init_k groups and then recursively
#' splits any group larger than max_size into two subclusters until all groups
#' satisfy the size constraint.
#'
#' @param hclust_obj An \code{hclust} object.
#' @param data A matrix or data.frame where rows correspond to the leaves of
#'   \code{hclust_obj}.
#' @param max_size Maximum allowed size of any final group.
#' @param init_k Initial number of groups to cut the dendrogram into before recursion.
#'
#' @return A named list of integer vectors. Each vector contains row indices
#'   into \code{data} corresponding to one final group.
#'
#' @export
split_dendrogram <- function(hclust_obj, data, max_size = 20, init_k = 200) {

  # Initial split into init_k groups
  cluster_assignments <- stats::cutree(hclust_obj, k = init_k)
  groups <- split(seq_along(cluster_assignments), cluster_assignments)

  final_groups <- list()
  group_id <- 1L

  split_recursive <- function(indices, data_subset, method) {

    if (length(indices) <= max_size) {
      final_groups[[paste0("group_", group_id)]] <<- indices
      group_id <<- group_id + 1L
      return(invisible(NULL))
    }

    # Split into two clusters
    d  <- stats::dist(data_subset)
    hc <- stats::hclust(d, method = method)
    sub_cut <- stats::cutree(hc, k = 2)

    subgroups <- split(indices, sub_cut)

    for (i in 1:2) {
      sg_idx <- subgroups[[i]]
      split_recursive(sg_idx, data[sg_idx, , drop = FALSE], method)
    }

    invisible(NULL)
  }

  for (g in groups) {
    if (length(g) <= max_size) {
      final_groups[[paste0("group_", group_id)]] <- g
      group_id <- group_id + 1L
    } else {
      split_recursive(g, data[g, , drop = FALSE], hclust_obj$method)
    }
  }

  return(final_groups)
}