# Plotting and annotation functions (4)

#' Filter data based on specified criteria
#'
#' @param cluster_dictionary Cluster information
#' @param cells_to_remove Cell identifiers or information
#' @param seu A Seurat object with numbat clones added.
#' @param sample_id Sample id.
#' @param mito_threshold Maximum percent mitochondrial reads.
#' @param nCount_threshold Minimum UMI count.
#' @param nFeature_threshold Minimum number of genes detected.
#' @param keep_ungenotyped If `TRUE`, cells numbat did not genotype are not marked for removal.
#' @return Modified Seurat object
#' @export
# Performance optimizations applied:
# - repeated_file_reads: Cache file reads to avoid redundant I/O
# - rownames_round_trip: Avoid unnecessary rownames conversions - keep as column when possible
# - multiple_joins: Combine multiple joins into single join operation where possible

annotate_filter_reason <- function(
  seu,
  sample_id,
  cluster_dictionary,
  cells_to_remove = NULL,
  mito_threshold = 10,
  nCount_threshold = 1000,
  nFeature_threshold = 1000,
  keep_ungenotyped = TRUE
) {
  if (is.null(cluster_dictionary[[sample_id]])) {
    stop("cluster_dictionary has no entry for ", sample_id, "; cannot annotate filter reasons")
  }

  cells_to_drop <- character(0)
  if (!is.null(cells_to_remove) && !is.null(cells_to_remove[[sample_id]])) {
    cells_to_drop <- cells_to_remove[[sample_id]][["cell"]]
    if (is.null(cells_to_drop)) {
      cells_to_drop <- character(0)
    }
  }

  meta <- seu@meta.data
  has_clone_col <- "clone_opt" %in% colnames(meta)

  # Cells without a numbat genotype (absent from clone_post) are kept since 2026-11-25
  # (keep_ungenotyped = TRUE): they still go through QC and the cell-type rule, and clone-based
  # analyses drop them on their own (is.na(clone_opt) / scna NA).
  clone_missing <- if (keep_ungenotyped) {
    rep(FALSE, nrow(meta))
  } else if (has_clone_col) {
    is.na(meta$clone_opt)
  } else {
    rep(TRUE, nrow(meta))
  }

  qc_fail <-
    meta$percent.mt >= mito_threshold |
    meta$nFeature_gene <= nFeature_threshold |
    meta$nCount_gene <= nCount_threshold

  # Whole-cluster removal (rod/APOE/low_qual/MALAT1 cluster labels) and the MALAT1-cluster step
  # were dropped on 2026-11-17 (#54): they removed ~24k tumor cells that pass per-cell QC. Rods
  # and non-photoreceptor cells are now removed per cell by the cell-type rule below, which
  # takes cluster-majority or cluster-marker support (annotate_celltype_m2()). `abbreviation` stays as a label.

  manual_remove <- if (length(cells_to_drop) > 0) {
    rownames(meta) %in% cells_to_drop
  } else {
    rep(FALSE, nrow(meta))
  }

  # Cell-type exclusion (annotate_celltype_m2(), #54): a non-photoreceptor-lineage per-cell
  # call confirmed by its calibrated marker panel. Never a cell numbat calls CNV-positive
  # (p_cnv > 0.5, 2026-12-02); diploid and ungenotyped cells only. Last in priority so the
  # earlier reasons keep their counts.
  celltype_remove <- if ("celltype_exclude" %in% colnames(meta)) {
    !is.na(meta$celltype_exclude) & meta$celltype_exclude
  } else {
    rep(FALSE, nrow(meta))
  }

  filter_reason <- dplyr::case_when(
    clone_missing ~ "clone_opt_na",
    qc_fail ~ "qc_fail",
    manual_remove ~ "manual_exclude",
    celltype_remove ~ "celltype_m2",
    TRUE ~ NA_character_
  )

  filter_keep <- is.na(filter_reason)

  reason_meta <- data.frame(
    filter_reason = filter_reason,
    filter_keep = filter_keep,
    stringsAsFactors = FALSE,
    row.names = rownames(meta)
  )

  Seurat::AddMetaData(seu, metadata = reason_meta)
}

#' Add numbat clones to a Seurat object, filter, re-cluster and save
#'
#' Adds numbat `clone_opt`/`GT_opt` to the sample's unfiltered object, applies the filters,
#'   re-clusters and saves the filtered object. Returns `NA` if the sample has no unfiltered
#'   object or the numbat result lacks clone calls.
#'
#' @param numbat_rds_file Path to one numbat result saved as `.rds` (`*_numbat.rds`).
#' @param seus Character vector of unfiltered Seurat `.rds` paths.
#' @param cluster_dictionary Per-sample cluster dictionary (see [read_cluster_dictionary()]).
#' @param large_clone_simplifications Named list (per sample) mapping numbat segment ids to
#'   SCNA labels, as from [compute_clone_simplifications()].
#' @param filter_expressions Optional filter expressions applied to the metadata.
#' @param cells_to_remove Per-sample cells to remove (see [read_cells_to_remove()]).
#' @param extension Suffix added to output file names.
#' @param leiden_cluster_file CSV with Leiden clusters from scanpy.
#' @param ... Passed on to the underlying function.
#' @return The path of the filtered object, or `NA_character_`.
#' @family Seurat QC and filtering
#' @export
filter_cluster_save_seu <- function(numbat_rds_file, seus, cluster_dictionary, large_clone_simplifications, filter_expressions = NULL, cells_to_remove, extension = "", leiden_cluster_file = "results/adata_filtered_metadata_0.25.csv", ...) {
  options(future.globals.maxSize = Inf)
  sample_id <- str_extract(numbat_rds_file, "SR[RX][0-9]+")
  numbat_dir <- fs::path_split(numbat_rds_file)[[1]][[2]]
  dir_create(glue("results/{numbat_dir}"))
  dir_create(glue("results/{numbat_dir}/{sample_id}"))
  names(seus) <- str_extract(seus, "SR[RX][0-9]+")
  seu_path <- seus[[sample_id]]
  if (is.null(seu_path) || is.na(seu_path)) {
    message("No unfiltered seu for ", sample_id, "; returning NA")
    return(NA_character_)
  }
  seu <- readRDS(seu_path)
  seu <- Seurat::RenameCells(seu, new.names = str_replace(colnames(seu), "\\.", "-"))
  mynb <- readRDS(numbat_rds_file)
  if (is.null(mynb[["clone_post"]]) || !all(c("clone_opt", "GT_opt") %in% colnames(mynb[["clone_post"]]))) {
    message("clone_post missing required columns (clone_opt, GT_opt) for ", sample_id, "; returning NA")
    return(NA_character_)
  }
  nb_clone_post <- mynb[["clone_post"]][, c("cell", "clone_opt", "GT_opt")] %>%
    dplyr::mutate(cell = str_replace(cell, "\\.", "-")) %>%
    tibble::column_to_rownames("cell")
  seu <- Seurat::AddMetaData(seu, nb_clone_post)
  all_cells_meta <- seu@meta.data
  if (!"gene_snn_res.0.2" %in% colnames(seu@meta.data)) {
    message("gene_snn_res.0.2 missing for ", sample_id, "; re-running FindNeighbors + seurat_cluster")
    if (!"gene_nn" %in% names(seu@graphs)) {
      seu <- FindNeighbors(seu, dims = 1:30, verbose = FALSE)
    }
    seu <- seurat_cluster(seu = seu, resolution = seq(0.2, 1.0, by = 0.2), reduction = "pca")
  }
  if (is.null(cluster_dictionary[[sample_id]])) {
    stop("cluster_dictionary has no entry for ", sample_id, "; cannot assign abbreviations")
  }
  test0 <- seu@meta.data["gene_snn_res.0.2"] %>%
    tibble::rownames_to_column("cell") %>%
    dplyr::mutate(gene_snn_res.0.2 = as.numeric(as.character(gene_snn_res.0.2))) %>%
    dplyr::left_join(cluster_dictionary[[sample_id]], by = "gene_snn_res.0.2") %>%
    dplyr::select("cell", "abbreviation") %>%
    tibble::column_to_rownames("cell")
  seu <- AddMetaData(seu, test0)
  if (is.null(large_clone_simplifications[[sample_id]])) {
    large_clone_simplifications <- tibble::tibble(scna = character(), seg = character())
  } else {
    large_clone_simplifications <-
      tibble::enframe(large_clone_simplifications[[sample_id]], "scna", "seg") %>%
      tidyr::unnest(seg) %>%
      dplyr::mutate(seg = as.character(seg))
  }

  scna_labels <- vapply(
    nb_clone_post$GT_opt,
    function(gt_opt) {
      wrapped <- wrap_scna_labels(simplify_gt_col(gt_opt, large_clone_simplifications))
      if (length(wrapped) == 0) {
        return(NA_character_)
      }
      as.character(wrapped[[1]])
    },
    FUN.VALUE = character(1)
  )

  scna_metadata <- data.frame(
    scna = scna_labels,
    row.names = rownames(nb_clone_post),
    stringsAsFactors = FALSE
  )

  scna_metadata <- scna_metadata[colnames(seu), , drop = FALSE]

  seu <- Seurat::AddMetaData(seu, scna_metadata)

  if (!all(c("filter_reason", "filter_keep") %in% colnames(seu@meta.data))) {
    stop("Missing filter metadata columns in input Seurat object for ", sample_id,
         ". Expected columns: filter_reason, filter_keep.")
  }

  scna_meta <- seu@meta.data[seu$filter_reason %in% c("qc_fail", "manual_exclude", "celltype_m2") | is.na(seu$filter_reason), ]
  qc_meta <- seu@meta.data[seu$filter_reason %in% c("manual_exclude", "celltype_m2") | is.na(seu$filter_reason), ]
  seu <- seu[, seu$filter_keep]

  filtered_seu_path <- glue("output/seurat/{sample_id}_filtered{extension}_seu.rds")

  # Cache check: if existing filtered_seu has the same post-filter cells, skip
  # expensive recomputation and only refresh metadata.
  meta_cols_to_refresh <- c("clone_opt", "GT_opt", "scna", "filter_reason", "filter_keep", "abbreviation",
                            "p_cnv", celltype_meta_cols())
  if (file.exists(filtered_seu_path)) {
    cached_seu <- tryCatch(readRDS(filtered_seu_path), error = function(e) NULL)
    if (!is.null(cached_seu) && identical(sort(colnames(cached_seu)), sort(colnames(seu)))) {
      message("Cell barcodes unchanged for ", sample_id, "; refreshing metadata only (skipping SCTransform/PCA/UMAP)")
      refresh_meta <- seu@meta.data[, base::intersect(meta_cols_to_refresh, colnames(seu@meta.data)), drop = FALSE]
      cached_seu <- Seurat::AddMetaData(cached_seu, refresh_meta)
      Project(cached_seu) <- sample_id
      add_hash_metadata(seu = cached_seu, filepath = filtered_seu_path)
      save_cell_barcodes_to_db(filtered_seu_path, sample_id, "filtered", colnames(cached_seu))
      cell_type_meta <- cached_seu@meta.data
      plot_filtering_timeline(all_cells_meta, scna_meta, qc_meta, cell_type_meta, sample_id)
      ggsave(glue("results/{sample_id}_filtering_timeline_{extension}.pdf"), width = 8, height = 4)
      return(filtered_seu_path)
    }
    message("Cell barcodes changed for ", sample_id, "; running full SCTransform/PCA/UMAP pipeline")
  }

  seu <- SCTransform(seu, assay = "gene", verbose = FALSE)
  seu <- RunPCA(seu, verbose = FALSE)
  seu <- RunUMAP(seu, dims = 1:30, verbose = FALSE)
  seu <- FindNeighbors(seu, dims = 1:30, verbose = FALSE)
  seu <- seurat_cluster(
    seu = seu, resolution = seq(0.2, 1.0, by = 0.2),
    reduction = "pca"
  )
  seu <- tryCatch(
    find_all_markers(seu, seurat_assay = "SCT"),
    error = function(e) {
      if (grepl("JoinLayers", conditionMessage(e), fixed = TRUE)) {
        warning("SCT marker JoinLayers failed for ", sample_id, "; using FindAllMarkers fallback.")
        seu <- PrepSCTFindMarkers(seu)
        seu@misc$markers[["clusters"]] <- FindAllMarkers(seu, assay = "SCT", verbose = FALSE)
        return(seu)
      }
      stop(e)
    }
  )
  Project(seu) <- sample_id
  add_hash_metadata(seu = seu, filepath = filtered_seu_path)
  save_cell_barcodes_to_db(filtered_seu_path, sample_id, "filtered", colnames(seu))

  cell_type_meta <- seu@meta.data
  plot_filtering_timeline(all_cells_meta, scna_meta, qc_meta, cell_type_meta, sample_id)
  ggsave(glue("results/{sample_id}_filtering_timeline_{extension}.pdf"), width = 8, height = 4)
  return(filtered_seu_path)
}

#' Filter data based on specified criteria
#'
#' @param numbat_rds_file File path
#' @param cluster_dictionary Cluster information
#' @param large_clone_simplifications Parameter for large clone simplifications
#' @param filter_expressions Parameter for filter expressions
#' @param cells_to_remove Cell identifiers or information
#' @param extension Character string (default: "")
#' @return Modified Seurat object
#' @export
prep_unfiltered_seu <- function(numbat_rds_file, cluster_dictionary, large_clone_simplifications, filter_expressions = NULL, cells_to_remove = NULL, extension = "") {
  options(future.globals.maxSize = Inf)
  sample_id <- str_extract(numbat_rds_file, "SR[RX][0-9]+")
  numbat_dir <- fs::path_split(numbat_rds_file)[[1]][[2]]
  dir_create(glue("results/{numbat_dir}"))
  dir_create(glue("results/{numbat_dir}/{sample_id}"))
  seu <- readRDS(glue("output/seurat/{sample_id}_seu.rds"))
  seu <- Seurat::RenameCells(seu, new.names = str_replace(colnames(seu), "\\.", "-"))
  mynb <- readRDS(numbat_rds_file)
  if (is.null(mynb[["clone_post"]]) || !all(c("clone_opt", "GT_opt") %in% colnames(mynb[["clone_post"]]))) {
    message("clone_post missing required columns (clone_opt, GT_opt) for ", sample_id, "; returning NA")
    return(NA_character_)
  }
  nb_clone_post <- mynb[["clone_post"]][, intersect(c("cell", "clone_opt", "GT_opt", "p_cnv"), colnames(mynb[["clone_post"]]))] %>%
    dplyr::mutate(cell = str_replace(cell, "\\.", "-")) %>%
    tibble::column_to_rownames("cell")
  seu <- Seurat::AddMetaData(seu, nb_clone_post)
  if (!"gene_snn_res.0.2" %in% colnames(seu@meta.data)) {
    message("gene_snn_res.0.2 missing for ", sample_id, "; re-running FindNeighbors + seurat_cluster")
    if (!"gene_nn" %in% names(seu@graphs)) {
      seu <- FindNeighbors(seu, dims = 1:30, verbose = FALSE)
    }
    seu <- seurat_cluster(seu = seu, resolution = c(0.2, 0.4, 0.6), reduction = "pca")
  }
  if (is.null(cluster_dictionary[[sample_id]])) {
    stop("cluster_dictionary has no entry for ", sample_id, "; cannot assign abbreviations")
  }
  test0 <- seu@meta.data["gene_snn_res.0.2"] %>%
    tibble::rownames_to_column("cell") %>%
    dplyr::mutate(gene_snn_res.0.2 = as.numeric(as.character(gene_snn_res.0.2))) %>%
    dplyr::left_join(cluster_dictionary[[sample_id]], by = "gene_snn_res.0.2") %>%
    dplyr::select("cell", "abbreviation") %>%
    tibble::column_to_rownames("cell")
  seu <- AddMetaData(seu, test0)
  if (is.null(large_clone_simplifications[[sample_id]])) {
    large_clone_simplifications <- tibble::tibble(scna = character(), seg = character())
  } else {
    large_clone_simplifications <-
      tibble::enframe(large_clone_simplifications[[sample_id]], "scna", "seg") %>%
      tidyr::unnest(seg) %>%
      dplyr::mutate(seg = as.character(seg))
  }

  scna_labels <- vapply(
    nb_clone_post$GT_opt,
    function(gt_opt) {
      wrapped <- wrap_scna_labels(simplify_gt_col(gt_opt, large_clone_simplifications))
      if (length(wrapped) == 0) {
        return(NA_character_)
      }
      as.character(wrapped[[1]])
    },
    FUN.VALUE = character(1)
  )

  scna_metadata <- data.frame(
    scna = scna_labels,
    row.names = rownames(nb_clone_post),
    stringsAsFactors = FALSE
  )

  scna_metadata <- scna_metadata[colnames(seu), , drop = FALSE]
  seu <- Seurat::AddMetaData(seu, scna_metadata)

  # Per-cell cell type (M2: plae 30 types) + calibrated marker support, every cell (#54).
  # Calibration: confident tumor cells passing QC (fall back to all QC-passing tumor cells).
  md <- seu@meta.data
  qc_ok <- md$nCount_gene > 1000 & md$nFeature_gene > 1000 & md$percent.mt < 10
  is_tumor <- !is.na(md$GT_opt) & md$GT_opt != ""
  calib <- qc_ok & is_tumor & if ("p_cnv" %in% colnames(md)) (!is.na(md$p_cnv) & md$p_cnv > 0.9) else TRUE
  if (sum(calib, na.rm = TRUE) < 50) calib <- qc_ok & is_tumor
  seu <- annotate_celltype_m2(seu, calib = calib %in% TRUE,
                              p_cnv = if ("p_cnv" %in% colnames(md)) md$p_cnv else NULL,
                              is_tumor = is_tumor)
  message("celltype exclusion for ", sample_id, ": ", sum(seu$celltype_exclude), " of ", ncol(seu),
          " cells (", sum(calib %in% TRUE), " calibration cells)")

  seu <- annotate_filter_reason(
    seu = seu,
    sample_id = sample_id,
    cluster_dictionary = cluster_dictionary
    # cells_to_remove = cells_to_remove
  )

  unfiltered_seu_path <- glue("output/seurat/{sample_id}_unfiltered_seu.rds")

  # Cache check: if existing unfiltered_seu has the same cells, skip expensive
  # recomputation (SCTransform/PCA/UMAP/clustering/markers) and only refresh metadata.
  meta_cols_to_refresh <- c("clone_opt", "GT_opt", "scna", "filter_reason", "filter_keep", "abbreviation",
                            "p_cnv", celltype_meta_cols())
  if (file.exists(unfiltered_seu_path)) {
    cached_seu <- tryCatch(readRDS(unfiltered_seu_path), error = function(e) NULL)
    if (!is.null(cached_seu) && identical(sort(colnames(cached_seu)), sort(colnames(seu)))) {
      message("Cell barcodes unchanged for ", sample_id, "; refreshing metadata only (skipping SCTransform/PCA/UMAP)")
      refresh_meta <- seu@meta.data[, base::intersect(meta_cols_to_refresh, colnames(seu@meta.data)), drop = FALSE]
      cached_seu <- Seurat::AddMetaData(cached_seu, refresh_meta)
      add_hash_metadata(seu = cached_seu, filepath = unfiltered_seu_path)
      return(unfiltered_seu_path)
    }
    message("Cell barcodes changed for ", sample_id, "; running full SCTransform/PCA/UMAP pipeline")
  }

  seu <- SCTransform(seu, assay = "gene", verbose = FALSE)
  seu <- RunPCA(seu, verbose = FALSE)
  seu <- RunUMAP(seu, dims = 1:30, verbose = FALSE)
  seu <- FindNeighbors(seu, dims = 1:30, verbose = FALSE)
  seu <- seurat_cluster(
    seu = seu, resolution = c(0.2, 0.4, 0.6),
    reduction = "pca"
  )
  seu <- tryCatch(
    find_all_markers(seu, seurat_assay = "SCT"),
    error = function(e) {
      if (grepl("JoinLayers", conditionMessage(e), fixed = TRUE)) {
        warning("SCT marker JoinLayers failed for ", sample_id, "; using FindAllMarkers fallback.")
        seu <- PrepSCTFindMarkers(seu)
        seu@misc$markers[["clusters"]] <- FindAllMarkers(seu, assay = "SCT", verbose = FALSE)
        return(seu)
      }
      stop(e)
    }
  )

  add_hash_metadata(seu = seu, filepath = unfiltered_seu_path)
  return(unfiltered_seu_path)
}

#' Filter data based on specified criteria
#'
#' @param filtered_seu_path File path
#' @return Modified Seurat object
#' @export
regress_filtered_seu <- function(filtered_seu_path) {
  sample_id <- str_extract(filtered_seu_path, "SR[RX][0-9]+")
  regressed_seu_path <- str_replace(filtered_seu_path, "_filtered", "_regressed")
  regressed_seu <- readRDS(filtered_seu_path)

  # Cache check: regression doesn't change cell barcodes, so if the cached file
  # exists with the same cells as the input, skip the expensive recomputation.
  if (file.exists(regressed_seu_path)) {
    cached_seu <- tryCatch(readRDS(regressed_seu_path), error = function(e) NULL)
    if (!is.null(cached_seu) && identical(sort(colnames(cached_seu)), sort(colnames(regressed_seu)))) {
      message("Cell barcodes unchanged for ", sample_id, "; skipping SCTransform/PCA/UMAP regression")
      return(regressed_seu_path)
    }
    message("Cell barcodes changed for ", sample_id, "; running full regression pipeline")
  }

  regressed_seu <- PercentageFeatureSet(regressed_seu, pattern = "^MT-", col.name = "percent.mt")
  regressed_seu <- SCTransform(regressed_seu, assay = "gene", vars.to.regress = c("percent.mt", "S.Score", "G2M.Score"), verbose = FALSE)
  regressed_seu <- RunPCA(regressed_seu, verbose = FALSE)
  regressed_seu <- RunUMAP(regressed_seu, dims = 1:30, verbose = FALSE)
  regressed_seu <- FindNeighbors(regressed_seu, dims = 1:30, verbose = FALSE)
  regressed_seu <- seurat_cluster(
    seu = regressed_seu, resolution = seq(0.2, 1.0, by = 0.2),
    reduction = "pca"
  )
  regressed_seu <- tryCatch(
    find_all_markers(regressed_seu, seurat_assay = "SCT"),
    error = function(e) {
      if (grepl("JoinLayers", conditionMessage(e), fixed = TRUE)) {
        warning("SCT marker JoinLayers failed for ", sample_id, "; using FindAllMarkers fallback.")
        regressed_seu <- PrepSCTFindMarkers(regressed_seu)
        regressed_seu@misc$markers[["clusters"]] <- FindAllMarkers(regressed_seu, assay = "SCT", verbose = FALSE)
        return(regressed_seu)
      }
      stop(e)
    }
  )
  add_hash_metadata(seu = regressed_seu, filepath = regressed_seu_path)
  return(regressed_seu_path)
}


#' Basic cell QC filter
#'
#' Keeps cells with `percent.mt < mito_threshold`, `nFeature_gene > nFeature_threshold` and
#'   `nCount_gene > nCount_threshold`.
#'
#' @param seu A Seurat object.
#' @param mito_threshold Maximum percent mitochondrial reads.
#' @param nCount_threshold Minimum UMI count.
#' @param nFeature_threshold Minimum number of genes detected.
#' @return The filtered Seurat object.
#' @family Seurat QC and filtering
#' @export
filter_sample_qc <- function(seu, mito_threshold = 10, nCount_threshold = 1000, nFeature_threshold = 1000) {
  #
  seu <-
    seu %>%
    subset(subset = percent.mt < mito_threshold & nFeature_gene > nFeature_threshold & nCount_gene > nCount_threshold) %>%
    identity()
}

#' Extract per-cell filtering metadata from an unfiltered Seurat RDS
#'
#' Reads the unfiltered Seurat object (output of prep_unfiltered_seu, which already
#' contains clone_opt, GT_opt, gene_snn_res.0.2, abbreviation, and scna metadata)
#' and returns a flat tibble of per-cell filtering flags.  No SCTransform, PCA,
#' UMAP, or marker detection is performed.
#'
#' @param seu_path Path to an unfiltered Seurat RDS (element of unfiltered_seus target).
#' @param cluster_dictionary Named list of per-sample tibbles with columns
#'   gene_snn_res.0.2, abbreviation, remove.
#' @param cells_to_remove Named list of per-sample tibbles with a "cell" column
#'   listing manually excluded barcodes.
#' @param large_clone_simplifications Named list of per-sample SCNA simplification
#'   vectors (passed through to identify sample_id only; not used for metadata
#'   derivation since scna is already in the unfiltered object).
#' @return A tibble with one row per cell and columns: cell, sample_id,
#'   nCount_gene, nFeature_gene, percent.mt, clone_opt_is_na, cluster,
#'   abbreviation, cluster_remove_flag, is_malat1, in_manual_exclude, scna.
#' @export
extract_filter_metadata <- function(
  seu_path,
  cluster_dictionary,
  cells_to_remove,
  large_clone_simplifications
) {
  if (is.na(seu_path)) return(NA)
  sample_id <- stringr::str_extract(seu_path, "SR[RX][0-9]+")
  if (is.na(sample_id)) warning("extract_filter_metadata: no SRR/SRX id in path ", seu_path)
  seu <- readRDS(seu_path)

  # .env: some objects carry their own sample_id column (SRX10264520-522 hold the run
  # accessions SRR13884243-245, NA for 24 cells), which data masking would keep (#56).
  meta <- seu@meta.data |>
    tibble::rownames_to_column("cell") |>
    tibble::as_tibble() |>
    dplyr::mutate(
      sample_id      = .env$sample_id,
      clone_opt_is_na = is.na(clone_opt),
      cluster        = as.numeric(as.character(gene_snn_res.0.2))
    )

  # cluster_remove_flag from cluster_dictionary
  if (!is.null(cluster_dictionary[[sample_id]])) {
    clusters_to_remove <- cluster_dictionary[[sample_id]] |>
      dplyr::filter(remove == "1") |>
      dplyr::pull(gene_snn_res.0.2)
    meta <- meta |>
      dplyr::mutate(cluster_remove_flag = cluster %in% clusters_to_remove)
  } else {
    meta <- meta |> dplyr::mutate(cluster_remove_flag = FALSE)
  }

  meta <- meta |>
    dplyr::mutate(is_malat1 = !is.na(abbreviation) & abbreviation == "MALAT1")

  manual_cells <- cells_to_remove[[sample_id]][["cell"]]
  if (is.null(manual_cells)) manual_cells <- character(0)
  meta <- meta |>
    dplyr::mutate(in_manual_exclude = cell %in% manual_cells)

  # Per-cell M2 cell-type exclusion (#54); FALSE for objects built before it.
  meta <- meta |>
    dplyr::mutate(celltype_m2_flag = if ("celltype_exclude" %in% names(meta)) {
      !is.na(celltype_exclude) & celltype_exclude
    } else FALSE)

  meta |>
    dplyr::select(
      cell, sample_id,
      nCount_gene, nFeature_gene, percent.mt,
      clone_opt_is_na, cluster, abbreviation,
      cluster_remove_flag, is_malat1, in_manual_exclude, celltype_m2_flag,
      scna,
      dplyr::any_of(c("filter_keep", "filter_reason", "GT_opt", "p_cnv",
                      "celltype_m2", "celltype_m2_group", "celltype_exclude", "celltype_support"))
    )
}

#' Simulate filtering pipeline on per-cell metadata and return staged cell counts
#'
#' Pure dplyr operation on the tibble from extract_filter_metadata.  No Seurat I/O.
#' Stages mirror the four snapshots used by plot_filtering_timeline.
#'
#' @param filter_meta Tibble from extract_filter_metadata (one row per cell).
#' @param mito_threshold Maximum percent.mt to retain (default 10).
#' @param nCount_threshold Minimum nCount_gene to retain (default 1000).
#' @param nFeature_threshold Minimum nFeature_gene to retain (default 1000).
#' @param include_cluster_removal Logical; apply cluster_remove_flag step (default TRUE).
#' @param include_malat1_removal Logical; remove MALAT1 cluster cells (default TRUE).
#' @param include_manual_removal Logical; apply manual exclusion list (default TRUE).
#' @param include_celltype_removal Logical; drop cells whose per-cell M2 call is rod, bipolar, RBC or microglia (default TRUE, #54).
#' @param include_clone_na_removal Remove cells without a numbat clone (off since ungenotyped
#'   cells are kept).
#' @return A tibble with columns: stage, scna, n_cells, pct_remaining.
#'   pct_remaining is the percentage of the pre-filter total at that stage.
#' @export
apply_filter_criteria <- function(
  filter_meta,
  mito_threshold          = 10,
  nCount_threshold        = 1000,
  nFeature_threshold      = 1000,
  include_cluster_removal = FALSE,  # no longer part of the filter (#54, 2026-11-17)
  include_malat1_removal  = FALSE,
  include_manual_removal  = TRUE,
  include_celltype_removal = TRUE,
  include_clone_na_removal = FALSE  # ungenotyped cells are kept since 2026-11-25
) {
  n_total <- nrow(filter_meta)
  if (!"celltype_m2_flag" %in% names(filter_meta)) filter_meta$celltype_m2_flag <- FALSE
  stage_cells <- list()

  stage_cells[["clone_na"]] <- filter_meta
  if (include_clone_na_removal) {
    stage_cells[["clone_na"]] <- dplyr::filter(stage_cells[["clone_na"]], !clone_opt_is_na)
  }

  stage_cells[["qc"]] <- stage_cells[["clone_na"]] |>
    dplyr::filter(
      percent.mt    < mito_threshold,
      nCount_gene   > nCount_threshold,
      nFeature_gene > nFeature_threshold
    )

  stage_cells[["cluster_removal"]] <- stage_cells[["qc"]]
  if (include_cluster_removal) {
    stage_cells[["cluster_removal"]] <- stage_cells[["cluster_removal"]] |>
      dplyr::filter(!cluster_remove_flag)
  }
  if (include_malat1_removal) {
    stage_cells[["cluster_removal"]] <- stage_cells[["cluster_removal"]] |>
      dplyr::filter(!is_malat1)
  }

  # Per-cell M2 cell-type exclusion (#54), applied after cluster removal as in
  # annotate_filter_reason().
  stage_cells[["celltype"]] <- stage_cells[["cluster_removal"]]
  if (include_celltype_removal) {
    stage_cells[["celltype"]] <- stage_cells[["celltype"]] |>
      dplyr::filter(!celltype_m2_flag)
  }

  stage_cells[["manual"]] <- stage_cells[["celltype"]]
  if (include_manual_removal) {
    stage_cells[["manual"]] <- stage_cells[["manual"]] |>
      dplyr::filter(!in_manual_exclude)
  }

  stage_names <- c("clone_na", "qc", "cluster_removal", "celltype", "manual")

  purrr::map_dfr(stage_names, function(stage) {
    stage_cells[[stage]] |>
      dplyr::count(scna, name = "n_cells") |>
      dplyr::mutate(
        stage         = stage,
        pct_remaining = round(100 * n_cells / n_total, 1)
      )
  }) |>
    dplyr::mutate(stage = factor(stage, levels = stage_names)) |>
    dplyr::select(stage, scna, n_cells, pct_remaining)
}

#' Sweep QC threshold combinations and plot cell survival landscape
#'
#' Calls apply_filter_criteria over a grid of mito/nCount/nFeature thresholds and
#' returns a faceted ggplot.  No Seurat I/O — operates entirely on the tibble from
#' extract_filter_metadata.
#'
#' @param filter_meta Tibble from extract_filter_metadata (can be combined across
#'   samples with dplyr::bind_rows).
#' @param param_grid Optional data frame with columns mito, nCount, nFeature.
#'   Defaults to expand.grid of c(5,10,15,20) x c(500,1000,2000) x c(500,1000,2000).
#' @return A ggplot2 object.
#' @export
plot_filter_sweep <- function(filter_meta, param_grid = NULL) {
  if (is.null(param_grid)) {
    param_grid <- expand.grid(
      mito     = c(5, 10, 15, 20),
      nCount   = c(500, 1000, 2000),
      nFeature = c(500, 1000, 2000),
      stringsAsFactors = FALSE
    )
  }

  results <- purrr::map_dfr(seq_len(nrow(param_grid)), function(i) {
    mito     <- param_grid[["mito"]][i]
    nCount   <- param_grid[["nCount"]][i]
    nFeature <- param_grid[["nFeature"]][i]
    apply_filter_criteria(
      filter_meta,
      mito_threshold     = mito,
      nCount_threshold   = nCount,
      nFeature_threshold = nFeature
    ) |>
      dplyr::filter(stage == "manual") |>
      dplyr::mutate(mito = mito, nCount = nCount, nFeature = nFeature)
  })

  results_long <- results |>
    tidyr::pivot_longer(
      cols      = c("mito", "nCount", "nFeature"),
      names_to  = "qc_metric",
      values_to = "threshold"
    )

  ggplot2::ggplot(results_long, ggplot2::aes(
    x     = threshold,
    y     = pct_remaining,
    color = scna,
    group = interaction(scna, qc_metric)
  )) +
    ggplot2::geom_line() +
    ggplot2::geom_point() +
    ggplot2::facet_wrap(~ qc_metric, scales = "free_x") +
    ggplot2::labs(
      x     = "Threshold value",
      y     = "% cells remaining (post all filters)",
      color = "SCNA"
    ) +
    ggplot2::theme_bw()
}

#' Read all hypoxia Seurat RDS files and pull hypoxia_score metadata
#'
#' @param files Seurat `.rds` paths; the sample id is the file-name prefix before the first
#'   `_`.
#' @return A tibble with columns: sample_id, file, cell, hypoxia_score
#' @export
read_all_hypoxia_scores <- function(files) {

    res <- purrr::map_dfr(files, function(f) {
  tryCatch({
    sample_id <- stringr::str_replace(basename(f), "^([^_]+)_.*$", "\\1")
    seu <- readRDS(f)                       # errors here are caught
    md <- seu@meta.data                     # errors here are also caught
    if (!"hypoxia_score" %in% colnames(md)) {
      warning("No hypoxia_score in meta.data for ", f)
      return(tibble::tibble(sample_id = sample_id, file = f, cell = rownames(md), hypoxia_score = NA_real_))
    }
    tibble::tibble(
      sample_id = sample_id,
      file = f,
      cell = rownames(md),
      hypoxia_score = md[["hypoxia_score"]]
    )
  }, error = function(e) {
    warning("Failed processing ", f, ": ", e$message)
    # return an empty tibble row (or whatever shape you prefer)
    tibble::tibble(sample_id = stringr::str_replace(basename(f), "^([^_]+)_.*$", "\\1"),
                   file = f,
                   cell = NA_character_,
                   hypoxia_score = NA_real_)
  })
})

    return(res)
}

#' Build a cohort object of diploid cells
#'
#' Takes the diploid (numbat `GT_opt` empty) tumour cells from each filtered object, plus
#'   photoreceptor precursors if requested, and merges or integrates them. A sample that fails
#'   is skipped with a message rather than stopping the build.
#'
#' @param filtered_seus_paths Character vector or list of filtered Seurat `.rds` paths; `NA`
#'   entries are skipped.
#' @param out_path Where to save the result.
#' @param integrate If `TRUE`, integrate the samples; otherwise merge them.
#' @param include_pr_precursor If `TRUE`, also keep photoreceptor-precursor cells.
#' @return The path of the saved object (`out_path`).
#' @family integration
#' @export
assemble_diploid_seu <- function(filtered_seus_paths,
                                 out_path = "output/seurat/diploid_seu.rds",
                                 integrate = TRUE,
                                 include_pr_precursor = TRUE) {
  paths <- unlist(filtered_seus_paths)
  paths <- paths[!is.na(paths)]
  sample_ids <- stringr::str_extract(paths, "SR[RX][0-9]+")

  # One unusable sample must not kill a multi-hour cohort build. Failures are
  # dropped to NULL with a loud message and are visible afterwards by their
  # absence from results/diploid_seu_composition.csv.
  safely_prep <- function(f) function(path, sample_id) {
    tryCatch(f(path, sample_id), error = function(e) {
      message("diploid prep failed for ", sample_id, ": ", conditionMessage(e))
      NULL
    })
  }

  cone_seus <- purrr::imap(
    purrr::set_names(paths, sample_ids),
    safely_prep(function(path, sample_id) {
      seu <- readRDS(path)
      # Key the diploid selection on GT_opt, numbat's own genotype string, NOT
      # on seu$scna. scna is a DISPLAY label from simplify_gt_col(), which
      # collapses to "" both for a genuinely diploid clone and for any clone
      # whose GT tokens miss the clone-simplification key -- the two are
      # indistinguishable downstream. Worse, that key currently never reaches
      # the labelling code at all: large_clone_simplifications_per_sample hands
      # back a label->seg list while filter_cluster_save_seu() indexes it by
      # sample_id, so EVERY cell in every saved object carries scna == "".
      # Selecting on scna would pool the entire low-hypoxia cohort as
      # "diploid". GT_opt sits on the same objects and is empty only for
      # numbat's normal clone. See docs/initial_clone_scna_audit.md.
      if (!"GT_opt" %in% colnames(seu@meta.data)) {
        stop("no GT_opt column in ", sample_id,
             "; cannot identify diploid cells safely")
      }
      # NA means the cell is absent from clone_post -- unknown, not diploid, so
      # it is excluded rather than assumed normal. (Cohort-wide this is
      # currently 0 cells; the guard is here so it stays that way.)
      diploid_mask <- !is.na(seu$GT_opt) & seu$GT_opt == ""
      if (!any(diploid_mask)) return(NULL)
      seu <- seu[, diploid_mask]
      for (assay_name in SeuratObject::Assays(seu)) {
        if (inherits(seu[[assay_name]], "Assay5"))
          seu[[assay_name]] <- SeuratObject::JoinLayers(seu[[assay_name]])
      }
      seu$sample_source <- sample_id
      # Per-cell M2 call (plae 30 types), stored on the filtered objects by
      # prep_unfiltered_seu() (#54, 2026-11-13). It replaces the cluster-level
      # plot_celltype_predictions() call, which labelled diploid cells like the tumor
      # cells sharing their cluster. Photoreceptor precursors are included by default;
      # include_pr_precursor = FALSE restores the cone-only selection.
      if (!"celltype_m2_group" %in% colnames(seu@meta.data)) {
        stop("no celltype_m2_group in ", sample_id, "; rebuild unfiltered_seus/filtered_seus")
      }
      keep_groups <- c("cone", if (include_pr_precursor) "pr_precursor")
      cone_mask <- !is.na(seu$celltype_m2_group) & seu$celltype_m2_group %in% keep_groups
      if (!any(cone_mask)) return(NULL)
      seu[, cone_mask]
    })
  ) |>
    purrr::compact()

  if (length(cone_seus) == 0) {
    stop("no sample yielded diploid cone cells; refusing to build an empty ",
         "diploid object")
  }
  # ncol() on a Seurat object is not reliably integer, so accumulate as double
  message("diploid panel: ", length(cone_seus), " samples contributed ",
          sum(vapply(cone_seus, function(s) as.numeric(ncol(s)), numeric(1))),
          " cells")

  if (integrate) {
    old_assay_version <- getOption("Seurat.object.assay.version")
    options(Seurat.object.assay.version = "v3")
    on.exit(options(Seurat.object.assay.version = old_assay_version), add = TRUE)

    cone_seus <- lapply(cone_seus, function(s) {
      Seurat::DefaultAssay(s) <- "gene"
      if (inherits(s[["gene"]], "Assay5")) {
        counts_mat <- GetAssayData(s[["gene"]], layer = "counts")
        s[["gene"]] <- CreateAssayObject(counts = counts_mat)
      }
      s[["SCT"]] <- NULL
      s
    })

    seu <- seuratTools::integration_workflow(cone_seus, resolution = c(0.2, 0.4), find_markers = FALSE)
  } else {
    seus_list <- as.list(cone_seus)
    seu <- seus_list[[1]]
    for (i in seq_along(seus_list)[-1]) {
      seu <- merge(seu, seus_list[[i]])
      for (assay_name in SeuratObject::Assays(seu)) {
        if (inherits(seu[[assay_name]], "Assay5"))
          seu[[assay_name]] <- SeuratObject::JoinLayers(seu[[assay_name]])
      }
    }
  }

  add_hash_metadata(seu = seu, filepath = out_path)
  out_path
}

#' Merge a low-hypoxia object with the diploid reference
#'
#' Converts both to v3 assays, removes shared cells from the diploid object, merges and saves.
#'
#' @param hypoxia_seu_path Path to the hypoxia-subset Seurat object.
#' @param diploid_seu_path Path to the diploid reference object (see [assemble_diploid_seu()]).
#' @param slug Short tag added to output file names.
#' @return The output path.
#' @family hypoxia
#' @export
merge_hypoxia_with_diploid <- function(hypoxia_seu_path, diploid_seu_path, slug) {
  sample_id <- stringr::str_extract(hypoxia_seu_path, "SR[RX][0-9]+")

  old_assay_version <- getOption("Seurat.object.assay.version")
  options(Seurat.object.assay.version = "v3")
  on.exit(options(Seurat.object.assay.version = old_assay_version), add = TRUE)

  prep_v3 <- function(s) {
    Seurat::DefaultAssay(s) <- "gene"
    if (inherits(s[["gene"]], "Assay5")) {
      counts_mat <- GetAssayData(s[["gene"]], layer = "counts")
      s[["gene"]] <- CreateAssayObject(counts = counts_mat)
    }
    s[["SCT"]] <- NULL
    s[["integrated"]] <- NULL
    s
  }

  hypoxia_seu <- prep_v3(readRDS(hypoxia_seu_path))
  diploid_seu  <- prep_v3(readRDS(diploid_seu_path))

  shared_cells <- intersect(colnames(hypoxia_seu), colnames(diploid_seu))
  if (length(shared_cells) > 0) {
    diploid_seu <- diploid_seu[, !colnames(diploid_seu) %in% shared_cells]
  }

  merged <- list(diploid = diploid_seu)
  merged[[sample_id]] <- hypoxia_seu
  seu <- seuratTools::integration_workflow(merged, resolution = c(0.2, 0.4), find_markers = FALSE)

  out_path <- glue::glue("output/seurat/{sample_id}_{slug}_diploid_merged.rds")
  saveRDS(seu, out_path)
  out_path
}

#' Add cell cycle Phase to a filtered Seurat object and save
#'
#' @param seu_path File path to filtered Seurat RDS
#' @param organism Character string (default: "human")
#' @return Path to updated RDS file
#' @export
add_phase_to_filtered_seu <- function(seu_path, organism = "human") {
  if (is.na(seu_path)) return(NA_character_)
  
  seu <- readRDS(seu_path)

  # AddModuleScore bins genes by mean expression (nbin = 24). When many genes tie at
  # the same mean, cut_number cannot make 24 bins ("Insufficient data values to
  # produce 24 bins": SRX10264524, SRX10831282, SRX10831286, SRX11133589,
  # SRX14116948, SRX22868105); fall back to fewer bins.
  scored <- NULL
  for (nbin in c(24, 12, 6)) {
    scored <- tryCatch(annotate_cell_cycle_without_1q(seu, organism = organism, nbin = nbin),
                       error = function(e) NULL)
    if (!is.null(scored)) break
  }
  # Never fail the filtered object over Phase: callers read this path (#54).
  if (is.null(scored)) {
    warning("cell-cycle scoring failed at nbin 24, 12 and 6; ", seu_path, " saved without Phase")
    return(seu_path)
  }
  if (nbin != 24) message("cell-cycle scoring used nbin = ", nbin, " for ", seu_path)

  saveRDS(scored, seu_path)
  seu_path
}



#' Cell-type labels accepted into the composite diploid
#'
#' Lower-case plae labels, both spellings (plot_celltype_predictions() assigns the
#' singular; objects carrying an older whole-object `type` column have the plural).
#' @param include_pr_precursor Include photoreceptor precursors (default TRUE, issue #54).
#' @return Character vector of lower-case labels.
#' @export
composite_celltypes <- function(include_pr_precursor = TRUE) {
  c("cone", "cones",
    if (include_pr_precursor) c("photoreceptor precursor", "photoreceptor precursors"))
}
