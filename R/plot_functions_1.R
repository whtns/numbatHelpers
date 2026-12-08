# Plotting and annotation functions (1)

#' numbat heatmap without the phylogeny
#'
#' Draws numbat's phylo heatmap (without the tree) with a clone annotation bar. The numbat
#'   object is copied first, so the caller's object is not modified.
#'
#' @param nb A numbat result object (R6).
#' @param myseu Seurat object of the same cells.
#' @param myannot Cell annotation data frame with `cell` and `clone_opt`.
#' @param mytitle Plot title.
#' @param sort_by Annotation column used to order cells.
#' @param show_segment_names_on_x If `TRUE`, label segments under the heatmap.
#' @param ... Passed to `nb$plot_phylo_heatmap()`.
#' @return A ggplot/patchwork.
#' @family heatmaps and clone trees
#' @export
plot_numbat <- function(nb, myseu, myannot, mytitle, sort_by = "clone_opt", show_segment_names_on_x = FALSE, ...) {
  # numbat objects are R6 (reference semantics): coercing clone_opt below would
  # otherwise rewrite the caller's object, and plot_clone_tree() on that same
  # object then sized nodes by the wrong clones. Work on a copy.
  if (inherits(nb, "R6")) nb <- nb$clone(deep = TRUE)
  if ("clone_opt" %in% colnames(nb$clone_post)) {
    nb$clone_post$clone_opt <- as.character(nb$clone_post$clone_opt)
  }
  if ("clone_opt" %in% colnames(myannot)) {
    myannot$clone_opt <- as.character(myannot$clone_opt)
  }
  all_clones <- na.omit(unique(c(as.character(myannot$clone_opt), as.character(nb$clone_post$clone_opt))))
  nclones <- max(as.integer(all_clones), na.rm = TRUE)
  clone_pal <- scales::hue_pal()(nclones) %>% set_names(as.character(1:nclones))
  myheatmap <- nb$plot_phylo_heatmap(
    pal_clone = clone_pal,
    pal_annot = clone_pal,
    annot = myannot,
    show_phylo = FALSE,
    sort_by = sort_by,
    annot_bar_width = 1,
    raster = FALSE,
    ...
  ) +
    ggplot2::labs(title = mytitle) +
    ggplot2::theme(legend.position = "none")

  .add_segment_labels_to_heatmap <- function(heatmap_obj, show_labels) {
    if (!isTRUE(show_labels)) {
      if (length(heatmap_obj) >= 2) {
        heatmap_obj[[2]] <- heatmap_obj[[2]] + ggplot2::theme(legend.position = "none", axis.text.x = ggplot2::element_blank())
      }
      return(heatmap_obj)
    }
    heatmap_obj <- heatmap_obj &
      ggplot2::theme(
        legend.position = "none",
        axis.text.x = ggplot2::element_blank(),
        axis.ticks.x = ggplot2::element_blank(),
        axis.title.x = ggplot2::element_blank()
      )
    heatmap_obj <- .add_segment_label_strip(heatmap_obj)
    heatmap_obj
  }
  myheatmap <- .add_segment_labels_to_heatmap(myheatmap, show_segment_names_on_x)
  return(myheatmap)
}

#' numbat heatmap with the phylogeny
#'
#' Like [plot_numbat()] but with the phylogeny shown.
#'
#' @param nb A numbat result object (R6).
#' @param myseu Seurat object of the same cells.
#' @param myannot Cell annotation data frame with `cell` and `clone_opt`.
#' @param mytitle Plot title.
#' @param show_segment_names_on_x If `TRUE`, label segments under the heatmap.
#' @param ... Passed to `nb$plot_phylo_heatmap()`.
#' @return A ggplot/patchwork.
#' @family heatmaps and clone trees
#' @export
plot_numbat_w_phylo <- function(nb, myseu, myannot, mytitle, show_segment_names_on_x = FALSE, ...) {
  # Copy first: see plot_numbat().
  if (inherits(nb, "R6")) nb <- nb$clone(deep = TRUE)
  if ("clone_opt" %in% colnames(nb$clone_post)) {
    nb$clone_post$clone_opt <- as.character(nb$clone_post$clone_opt)
  }
  if ("clone_opt" %in% colnames(myannot)) {
    myannot$clone_opt <- as.character(myannot$clone_opt)
  }
  all_clones <- na.omit(unique(c(as.character(myannot$clone_opt), as.character(nb$clone_post$clone_opt))))
  nclones <- max(as.integer(all_clones), na.rm = TRUE)
  mypal <- scales::hue_pal()(nclones) %>% set_names(as.character(1:nclones))
  myheatmap <- nb$plot_phylo_heatmap(
    pal_clone = mypal,
    annot = myannot,
    show_phylo = TRUE,
    annot_bar_width = 1,
    ...
  ) + ggplot2::labs(title = mytitle)

  if (isTRUE(show_segment_names_on_x)) {
    myheatmap <- myheatmap &
      ggplot2::theme(
        axis.text.x = ggplot2::element_blank(),
        axis.ticks.x = ggplot2::element_blank(),
        axis.title.x = ggplot2::element_blank()
      )
    myheatmap <- .add_segment_label_strip(myheatmap)
  }
  return(myheatmap)
}

# Segment names drawn in an un-faceted strip under the numbat heatmap. p_segs is
# facet_grid(. ~ CHROM, space = "free") with zero panel spacing, so laying the
# facets end to end gives one genome-wide x that maps linearly onto the heatmap
# width. ggrepel repels per panel; one strip panel lets it see every label, so
# none are dropped or overlap (geom_text(check_overlap = TRUE) dropped them).
.add_segment_label_strip <- function(heatmap_obj, strip_height = 0.12, label_size = 2.8) {
  n <- length(heatmap_obj)
  if (n < 1) return(heatmap_obj)
  p_segs <- heatmap_obj[[n]]
  if (is.null(p_segs$data) || !all(c("seg", "CHROM", "seg_start", "seg_end") %in% colnames(p_segs$data))) {
    return(heatmap_obj)
  }
  layout <- ggplot2::ggplot_build(p_segs)$layout
  panels <- layout$layout %>%
    dplyr::arrange(PANEL) %>%
    dplyr::mutate(
      CHROM = as.character(CHROM),
      x_min = purrr::map_dbl(PANEL, ~ layout$panel_params[[.x]]$x.range[1]),
      x_max = purrr::map_dbl(PANEL, ~ layout$panel_params[[.x]]$x.range[2]),
      offset = cumsum(x_max - x_min) - (x_max - x_min)
    ) %>%
    dplyr::select(CHROM, x_min, x_max, offset)
  total <- sum(panels$x_max - panels$x_min)
  seg_labels <- p_segs$data %>%
    dplyr::mutate(CHROM = as.character(CHROM)) %>%
    dplyr::distinct(CHROM, seg, seg_start, seg_end) %>%
    dplyr::inner_join(panels, by = "CHROM") %>%
    dplyr::mutate(x = offset + (seg_start + seg_end) / 2 - x_min) %>%
    dplyr::arrange(x)
  chrom_breaks <- panels$offset[-1]

  strip <- ggplot2::ggplot(seg_labels, ggplot2::aes(x = x, y = 0, label = seg)) +
    ggplot2::geom_segment(
      data = data.frame(x = chrom_breaks),
      ggplot2::aes(x = x, xend = x, y = 0, yend = -0.12),
      inherit.aes = FALSE, colour = "gray70", linewidth = 0.2
    ) +
    ggrepel::geom_text_repel(
      angle = 90, hjust = 1, direction = "x", nudge_y = -0.35,
      size = label_size, max.overlaps = Inf, min.segment.length = 0,
      segment.size = 0.2, segment.colour = "gray55", box.padding = 0.05,
      force_pull = 0.5, seed = 1, xlim = c(0, total)
    ) +
    ggplot2::scale_x_continuous(limits = c(0, total), expand = ggplot2::expansion(0)) +
    ggplot2::scale_y_continuous(limits = c(-1, 0), expand = ggplot2::expansion(0)) +
    ggplot2::coord_cartesian(clip = "off") +
    ggplot2::theme_void() +
    ggplot2::theme(plot.margin = ggplot2::margin(0, 0, 0, 0))

  heatmap_obj[[n]] <- p_segs + ggplot2::theme(strip.text = ggplot2::element_blank())
  plots <- lapply(seq_len(n), function(i) heatmap_obj[[i]])
  widths <- heatmap_obj$patches$layout$widths
  patchwork::wrap_plots(
    c(plots, rep(list(patchwork::plot_spacer()), n - 1), list(strip)),
    ncol = n, byrow = TRUE,
    widths = widths, heights = c(1, strip_height),
    guides = "collect"
  )
}

safe_plot_numbat <- purrr::safely(plot_numbat, otherwise = NA_real_)
safe_plot_numbat_w_phylo <- purrr::safely(plot_numbat_w_phylo, otherwise = NA_real_)

#' Per-cell CNV posterior along each segment
#'
#' Plots each cell's CNV posterior (`p_cnv`) per segment, coloured by CNV state, with the clone
#'   as a tile strip.
#'
#' @param phylo_plot_output Per-cell, per-segment table (numbat `joint_post` joined with
#'   `clone_opt`), with a `cell_index` column giving each cell's position on the x axis.
#' @param chrom Chromosome to show.
#' @param p_min Posterior threshold line.
#' @return A ggplot.
#' @family heatmaps and clone trees
#' @export
#' @examples
#' nb <- readRDS(numbatHelpers_example("SRX0000001/SRX0000001_numbat.rds"))
#'
#' # order cells by clone, then by mean posterior
#' cp <- nb$clone_post[order(nb$clone_post$clone_opt, nb$clone_post$p_cnv), ]
#' d <- merge(nb$joint_post, cp[, c("cell", "clone_opt")], by = "cell")
#' d$cell_index <- match(d$cell, cp$cell)
#'
#' plot_variability_at_SCNA(d[d$seg %in% c("1a", "7b", "16a", "21a"), ])
plot_variability_at_SCNA <- function(phylo_plot_output, chrom = "1", p_min = 0.9) {
  plot_input <- phylo_plot_output
  plot_input$seg <- factor(plot_input$seg, levels = stringr::str_sort(unique(plot_input$seg), numeric = TRUE))
  plot_input <- plot_input[order(plot_input$seg), ]
  plot_input$cnv_state <- dplyr::case_when(
    plot_input$cnv_state == "amp" ~ "gain",
    plot_input$cnv_state == "bamp" ~ "balanced gain",
    plot_input$cnv_state == "del" ~ "loss",
    plot_input$cnv_state == "loh" ~ "CNLoH",
    TRUE ~ plot_input$cnv_state
  )
  p_cnv_plot <- plot_input %>%
    dplyr::group_by(seg) %>%
    dplyr::filter(!all(is.na(LLR))) %>%
    ggplot2::ggplot(ggplot2::aes(x = cell_index, y = p_cnv)) +
    ggplot2::geom_point(ggplot2::aes(color = cnv_state), size = 0.1, alpha = 0.1) +
    ggplot2::geom_hline(ggplot2::aes(yintercept = p_min), linetype = 'dashed', color = "grey") +
    ggplot2::scale_x_reverse() +
    ggplot2::scale_color_manual(values = c(
      "gain" = "#7f180f",
      "balanced gain" = "pink",
      "loss" = "#010185",
      "CNLoH" = "#387229"
    )) +
    ggplot2::labs(color = "SCNA state", fill = "Clone", y = "Probability of SCNA") +
    ggplot2::facet_wrap(~seg) +
    ggplot2::geom_tile(ggplot2::aes(y = -0.2, height = 0.1, fill = factor(clone_opt))) +
    ggplot2::theme_minimal() +
    ggplot2::theme(
      axis.title.x = ggplot2::element_blank(),
      axis.text.x = ggplot2::element_blank()
    ) +
    ggplot2::guides(color = ggplot2::guide_legend(override.aes = list(size = 5, alpha = 1)))
  return(p_cnv_plot)
}

#' Read the cluster dictionary
#'
#' Reads a tab-separated cluster dictionary and splits it by `sample_id`.
#'
#' @param cluster_dictionary_path Path to the dictionary (TSV despite the `.csv` default name).
#' @return A named list of data frames, one per sample.
#' @family cell cycle and clusters
#' @export
read_cluster_dictionary <- function(cluster_dictionary_path = "data/cluster_dictionary.csv") {
  cluster_dictionary <- read_tsv(cluster_dictionary_path) %>%
    split(.$sample_id)

  return(cluster_dictionary)
}

#' Label clusters with cell-cycle phases at one resolution
#'
#' Reads a Seurat object and joins the per-cluster phase labels from `cluster_order` at the
#'   requested resolution.
#'
#' @param seu_path Path to a Seurat object saved as `.rds` (typically `*_filtered_seu.rds`).
#' @param cluster_order Named list of cluster-order tables keyed by file name (as from
#'   [read_cluster_orders_table()]), or `NULL` to use the clusters as found.
#' @param assay Seurat assay to use.
#' @param resolution Index into the per-file cluster-order list (which resolution to use).
#' @param phase_levels Character vector of cell-cycle phase labels, in display order.
#' @return The Seurat object with phase labels added.
#' @family cell cycle and clusters
#' @export
assign_phase_cluster_at_resolution <- function(seu_path = NULL, cluster_order = NULL, assay = "SCT", resolution = 1, phase_levels = c("pm", "g1", "g1_s", "s", "s_g2", "g2", "g2_m", "hsp", "hypoxia", "other", "s_star")) {
  #

	file_id <- fs::path_file(seu_path)

	tumor_id <- str_extract(seu_path, "SR[RX][0-9]+")

	sample_id <- tumor_id

	message(file_id)
	cluster_order_entry <- cluster_order[[file_id]]
	if (is.null(cluster_order_entry)) {
	  candidate <- grep(paste0("^", tumor_id, "_"), names(cluster_order), value = TRUE)
	  if (length(candidate) > 0) cluster_order_entry <- cluster_order[[candidate[[1]]]]
	}
	cluster_order <- cluster_order_entry

  seu <- readRDS(seu_path)

  # start loop ------------------------------

  single_cluster_order <- NULL

  if (!is.null(cluster_order)) {
    single_cluster_order <- cluster_order[[resolution]]

    group.by <- unique(single_cluster_order$resolution)
  }

  if (!is.null(single_cluster_order)) {
    single_cluster_order <-
      single_cluster_order |>
      dplyr::mutate(order = dplyr::row_number()) %>%
      dplyr::filter(!is.na(clusters)) %>%
      dplyr::mutate(clusters = as.character(clusters))

    group.by <- unique(single_cluster_order$resolution)

    seu@meta.data$clusters <- seu@meta.data[[group.by]]

    seu_meta <- seu@meta.data %>%
      tibble::rownames_to_column("cell") %>%
      dplyr::select(-any_of(c("phase_level", "order"))) %>%
      dplyr::left_join(single_cluster_order, by = "clusters") %>%
      dplyr::select(-clusters) %>%
      dplyr::rename(phase_level = phase) %>%
      identity()

    phase_levels <- phase_levels[phase_levels %in% unique(seu_meta$phase_level)]

    seu_meta <-
      seu_meta %>%
      tidyr::unite("clusters", all_of(c("phase_level", group.by)), remove = FALSE) %>%
      dplyr::arrange(phase_level, order) %>%
      dplyr::mutate(clusters = factor(clusters, levels = unique(clusters))) %>%
      tibble::column_to_rownames("cell") %>%
      identity()

    seu@meta.data <- seu_meta[rownames(seu@meta.data), ]

    seu <- tryCatch(
      find_all_markers(seu, metavar = "clusters", seurat_assay = "SCT"),
      error = function(e) {
        if (grepl("JoinLayers", conditionMessage(e), fixed = TRUE)) {
          warning("SCT marker JoinLayers failed; using stash_marker_features fallback.")
          seu@misc$markers[["clusters"]] <- seuratTools:::stash_marker_features("clusters", seu, seurat_assay = "SCT")
          return(seu)
        }
        stop(e)
      }
    )

    seu@meta.data$clusters <- forcats::fct_drop(seu@meta.data$clusters)

    # mysec ------------------------------

    heatmap_features <-
      seu@misc$markers[["clusters"]][["presto"]] %>%
      dplyr::filter(Gene.Name %in% VariableFeatures(seu))

    tidy_eval_arrange <- function(.data, ...) {
      .data %>%
        arrange(...)
    }
  }

  add_hash_metadata(seu = seu, filepath = seu_path)

  return(seu_path)
}

#' Distribution of clones across clusters
#'
#' Tabulates and tests how each numbat clone is distributed over clusters, optionally
#'   restricted to the clones of one SCNA comparison.
#'
#' @param seu_path Path to a Seurat object saved as `.rds` (typically `*_filtered_seu.rds`).
#' @param cluster_order Named list of cluster-order tables keyed by file name (as from
#'   [read_cluster_orders_table()]), or `NULL` to use the clusters as found.
#' @param group.by Metadata column holding the cluster assignment.
#' @param assay Seurat assay to use.
#' @param height Plot height in inches.
#' @param width Plot width in inches.
#' @param equalize_scna_clones If `TRUE`, downsample so each SCNA clone has the same number of
#'   cells.
#' @param phase_levels Character vector of cell-cycle phase labels, in display order.
#' @param kept_phases Phases to keep; `NULL` keeps all of `phase_levels`.
#' @param large_clone_comparisons Named list (per sample) of clone comparisons such as
#'   `"2_v_1_1q+"`; the clones named in the comparison matching `scna_of_interest` are kept.
#' @param scna_of_interest SCNA (e.g. `"1q"`, `"16q"`) whose clone comparison is used.
#' @param min_cells_per_cluster Clusters with fewer cells are dropped.
#' @param return_plots If `TRUE`, return the plot objects instead of the output path.
#' @param split_columns Metadata column used to split heatmap columns.
#' @param pairwise If `TRUE`, test clones pairwise.
#' @return A table of clone counts per cluster, or the plots if `return_plots = TRUE`.
#' @family cell cycle and clusters
#' @export
calculate_clone_distribution <- function(seu_path = NULL, cluster_order = NULL, group.by = "SCT_snn_res.0.6", assay = "SCT", height = 5, width = 9, equalize_scna_clones = FALSE, phase_levels = c("pm", "g1", "g1_s", "s", "s_g2", "g2", "g2_m", "hsp", "hypoxia", "other", "s_star"), kept_phases = NULL, large_clone_comparisons = NULL, scna_of_interest = "1q", min_cells_per_cluster = 50, return_plots = FALSE, split_columns = "clusters", pairwise = TRUE) {
  if (is.list(seu_path)) {
    seu_path <- unlist(seu_path, use.names = FALSE)[[1]]
  }

  kept_phases <- kept_phases %||% phase_levels

  file_id <- fs::path_file(seu_path)
  
  tumor_id <- str_extract(seu_path, "SR[RX][0-9]+")
  
  sample_id <- str_remove(fs::path_file(seu_path), "_filtered_seu.*")
  
  message(file_id)
  if (!is.null(cluster_order) && file_id %in% names(cluster_order)) {
    cluster_order <- cluster_order[[file_id]]
  } else {
    cluster_order <- NULL
  }

  full_seu <- readRDS(seu_path)

  full_seu$scna[full_seu$scna == ""] <- ".diploid"
  full_seu$scna <- factor(full_seu$scna)

  # subset by retained clones ------------------------------
  retained_clones <- sort(unique(full_seu$clone_opt))
  if (!is.null(large_clone_comparisons) && sample_id %in% names(large_clone_comparisons)) {
    clone_comparisons <- names(large_clone_comparisons[[sample_id]])
    clone_comparison <- clone_comparisons[str_detect(clone_comparisons, scna_of_interest)]
    if (length(clone_comparison) > 0) {
      retained_clones <- clone_comparison %>%
        str_extract("[0-9]_v_[0-9]") %>%
        str_split("_v_", simplify = TRUE)
    }
  }

  file_slug <- str_remove(fs::path_file(seu_path), "_filtered_seu.*")
  plot_path <- tempfile(tmpdir = "results/numbat_sridhar", fileext = ".pdf")
  table_path <- tempfile(tmpdir = "results/numbat_sridhar", fileext = ".xlsx")

  pdf(plot_path, height = height, width = width)

  pairwise_seu_tables <- list()
  processed_any_resolution <- FALSE
  for (resolution in names(cluster_order)) {
    processed_any_resolution <- TRUE
    # start loop ------------------------------

    seu <- full_seu[, full_seu$clone_opt %in% retained_clones]

    if (!is.null(cluster_order)) {
      single_cluster_order <- cluster_order[[resolution]]

      group.by <- unique(single_cluster_order$resolution)
    }


    if (!is.null(single_cluster_order)) {
      single_cluster_order <-
        single_cluster_order |>
        dplyr::mutate(order = dplyr::row_number()) %>%
        dplyr::filter(!is.na(clusters)) %>%
        dplyr::mutate(clusters = as.character(clusters))

      group.by <- unique(single_cluster_order$resolution)

      seu@meta.data$clusters <- seu@meta.data[[group.by]]

      seu_meta <- seu@meta.data %>%
        tibble::rownames_to_column("cell") %>%
        dplyr::select(-any_of(c("phase_level", "order"))) %>%
        dplyr::left_join(single_cluster_order, by = "clusters") %>%
        dplyr::select(-clusters) %>%
        dplyr::rename(phase_level = phase) %>%
        identity()

      phase_levels <- phase_levels[phase_levels %in% unique(seu_meta$phase_level)]

      seu_meta <-
        seu_meta %>%
        tidyr::unite("clusters", all_of(c("phase_level", group.by)), remove = FALSE) %>%
        dplyr::arrange(phase_level, order) %>%
        dplyr::mutate(clusters = factor(clusters, levels = unique(clusters))) %>%
        tibble::column_to_rownames("cell") %>%
        identity()

      seu@meta.data <- seu_meta[rownames(seu@meta.data), ]

      seu <- seu[, seu$phase_level %in% kept_phases]
      seu <- tryCatch(
        find_all_markers(seu, metavar = "clusters", seurat_assay = "SCT"),
        error = function(e) {
          if (grepl("JoinLayers", conditionMessage(e), fixed = TRUE)) {
            warning("SCT marker JoinLayers failed; using stash_marker_features fallback.")
            seu@misc$markers[["clusters"]] <- seuratTools:::stash_marker_features("clusters", seu, seurat_assay = "SCT")
            return(seu)
          }
          stop(e)
        }
      )

      seu@meta.data$clusters <- forcats::fct_drop(seu@meta.data$clusters)

      # mysec ------------------------------

      heatmap_features <-
        seu@misc$markers[["clusters"]][["presto"]] %>%
        dplyr::filter(Gene.Name %in% VariableFeatures(seu))

      tidy_eval_arrange <- function(.data, ...) {
        .data %>%
          arrange(...)
      }
      #
      single_cluster_order_vec <-
        seu@meta.data %>%
        dplyr::select(clusters, !!group.by) %>%
        dplyr::arrange(clusters, !!sym(group.by)) %>%
        dplyr::select(clusters, !!group.by) |>
        dplyr::distinct(.data[[group.by]], .keep_all = TRUE) |>
        dplyr::mutate(!!group.by := as.character(.data[[group.by]])) |>
        tibble::deframe() |>
        identity()

      heatmap_features[["Cluster"]] <-
        factor(heatmap_features[["Cluster"]], levels = levels(seu_meta$clusters))

      heatmap_features <-
        heatmap_features %>%
        dplyr::group_by(Gene.Name) |>
        dplyr::slice_max(order_by = Average.Log.Fold.Change, n = 1) |>
        dplyr::ungroup() |>
        dplyr::arrange(Cluster, desc(Average.Log.Fold.Change)) |>
        group_by(Cluster) %>%
        slice_head(n = 5) %>%
        dplyr::filter(Gene.Name %in% VariableFeatures(seu)) %>%
        dplyr::ungroup() %>%
        dplyr::distinct(Gene.Name, .keep_all = TRUE) |>
        identity()
    } else {
      heatmap_features <-
        seu@misc$markers[[group.by]][["presto"]]

      single_cluster_order <- levels(seu@meta.data[[group.by]]) %>%
        set_names(.)

      seu@meta.data[[group.by]] <-
        factor(seu@meta.data[[group.by]], levels = single_cluster_order)

      group_by_clusters <- seu@meta.data[[group.by]]

      seu@meta.data$clusters <- names(single_cluster_order[group_by_clusters])

      seu@meta.data$clusters <- factor(seu@meta.data$clusters, levels = unique(setNames(names(single_cluster_order), single_cluster_order)[levels(seu@meta.data[[group.by]])]))

      heatmap_features <-
        heatmap_features %>%
        dplyr::arrange(Cluster) %>%
        group_by(Cluster) %>%
        slice_head(n = 6) %>%
        dplyr::filter(Gene.Name %in% rownames(seu@assays$SCT@scale.data)) %>%
        dplyr::filter(Gene.Name %in% VariableFeatures(seu)) %>%
        identity()
    }

    all_seu_plot <- plot_distribution_of_clones_across_clusters(seu, seu_name = sample_id, var_x = "scna", var_y = "clusters")

    if (pairwise) {
      pairwise_seu_plots <- list()

      scna_clones <- unique(sort(as.factor(seu@meta.data$scna)))

      pairwise_clone_vectors <-
        bind_cols(scna_clones[-length(scna_clones)], scna_clones[-1]) %>%
        t() %>%
        as.data.frame() %>%
        as.list() %>%
        map(as.character) %>%
        identity()

      names(pairwise_clone_vectors) <- map(pairwise_clone_vectors, ~ paste(., collapse = "_v_"))


      pairwise_res <- imap(pairwise_clone_vectors, make_pairwise_plots, seu, sample_id, var_y = "phase_level")

      pairwise_seu_plots <- map(pairwise_res, "plot") |>
        map(~ {
          .x + labs(title = sample_id, subtitle = resolution)
        })

      pairwise_seu_tables[resolution] <- map(pairwise_res, "table")

      print(pairwise_seu_plots)
    }
  }

  if (!processed_any_resolution) {
    dev.off()
    return(list("table" = NA_character_, "plot" = NA_character_, "sample_id" = sample_id))
  }

  dev.off()

  table_path <- writexl::write_xlsx(pairwise_seu_tables, table_path)

  return(list("table" = table_path, "plot" = plot_path, "sample_id" = sample_id))
}