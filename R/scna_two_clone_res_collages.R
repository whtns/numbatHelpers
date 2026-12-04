# Two-clone (acquiring vs immediately-preceding) marker-heatmap collages of an
# SCNA subclone across the full clustering-resolution sweep.
#
# For a given SCNA of interest (e.g. "1q", "2p", "16q"), large_clone_comparisons
# names the comparison `<N>_v_<M>_<scna>` where numbat clone N ACQUIRED the SCNA
# and clone M is the immediately preceding clone WITHOUT it. This restricts the
# object to exactly those two clones and emits one marker-heatmap + phase-scatter
# collage per requested resolution -- the same plot as
# plot_hypoxia_low_res_collages / plot_seu_marker_heatmap, but showing only the
# two compared clones so the SCNA effect can be read against its own background.
#
# Design mirrors plot_hypoxia_low_res_collages(): reuse the proven
# plot_seu_marker_heatmap() (which already displays clones via clone_opt, drops
# the clone annotation gracefully when only one clone survives filtering, and
# guards degenerate subsets) rather than plot_seu_marker_heatmap_by_scna(), which
# assumes >= 2 surviving `scna` levels and dies "subscript out of bounds" on
# degenerate two-clone subsets.

#' Ensure a Seurat object carries S.Score / G2M.Score
#'
#' Adds Tirosh cell-cycle scores via [Seurat::CellCycleScoring()] when they are
#' absent, scoring on the full-gene assay ("gene"/"RNA") -- the SCT assay has too
#' few distinct mean-expression values and errors "Insufficient data values to
#' produce N bins". Restores the original default assay. Falls back to 0/"G1" only
#' if scoring fails outright. Mirrors the guarded block in
#' `load_and_save_hypoxia_score()`.
#'
#' @param seu A Seurat object.
#' @return `seu` with `S.Score`, `G2M.Score`, `Phase` present.
#' @keywords internal
.ensure_cc_scores <- function(seu) {
  if (all(c("G2M.Score", "S.Score") %in% colnames(seu@meta.data))) return(seu)
  score_assay <- intersect(c("gene", "RNA"), Seurat::Assays(seu))
  orig_assay  <- Seurat::DefaultAssay(seu)
  tryCatch({
    if (length(score_assay) > 0) Seurat::DefaultAssay(seu) <- score_assay[1]
    seu <- Seurat::CellCycleScoring(
      seu, s.features = Seurat::cc.genes$s.genes,
      g2m.features = Seurat::cc.genes$g2m.genes, set.ident = FALSE)
    Seurat::DefaultAssay(seu) <- orig_assay
    seu
  }, error = function(e) {
    message("CellCycleScoring failed (", conditionMessage(e),
            "); setting CC scores to 0.")
    seu$S.Score <- 0; seu$G2M.Score <- 0; seu$Phase <- "G1"
    Seurat::DefaultAssay(seu) <- orig_assay
    seu
  })
}

#' Ensure a Seurat object carries `hypoxia_score` and a `mito_score`
#'
#' The SCNA collages annotate their heatmap columns with the per-cell hypoxia and
#' mitochondrial scores. [add_hypoxia_score()] is what produces them in the
#' pipeline, but only the hypoxia-split objects have been through it -- the
#' `*_filtered_seu.rds` set the FILTERED collages are built from predates that
#' step, so the columns have to be computed here.
#'
#' Also derives `mito_score`, the mitochondrial module score in its natural
#' orientation. [add_hypoxia_score()] stores `MT` already multiplied by -1 (so
#' that averaging it with `hypoxia` gives the composite `hypoxia_score`);
#' annotating with `MT` directly would read backwards -- pale where mitochondrial
#' content is highest.
#'
#' Computed ONCE PER SAMPLE, on the whole object, and cached in the `cell_scores`
#' table of `batch_hashes.sqlite` (keyed on the source `.rds`, alongside the
#' other per-cell numerics in `cell_qc_values`). Two reasons:
#'
#' * `hypoxia_score` is rescaled to \[0, 1\] over whatever cells it is computed on.
#'   Scoring a two-clone subset would put its 0 and 1 at the subset's extremes,
#'   so no two panels -- and neither of the two-clone / all-clone views of the
#'   same sample -- would share a scale. Score the full object, then subset.
#' * The same `*_filtered_seu.rds` feeds the two-clone and all-clone builders
#'   once per SCNA of interest, so an uncached score would be recomputed four or
#'   more times per sample: [add_hypoxia_score()] pulls all of MSigDB and runs
#'   [Seurat::AddModuleScore()] on every cell each time.
#'
#' The cache is reused only when it covers every cell of the object handed in
#' (see [read_cell_scores_from_db()]), so a differently-filtered object rescores
#' rather than silently inheriting another subset's rescaled values.
#'
#' @param seu A Seurat object.
#' @param cache_path Path to the `.rds` `seu` was read from; the cache key.
#'   `NULL` disables caching (always recompute, never write).
#' @param sqlite_path Path to the metadata SQLite database.
#' @return `seu` with `hypoxia_score` and `mito_score` present, or unchanged if
#'   scoring fails -- the caller then simply omits those annotations.
#' @keywords internal
.ensure_hypoxia_scores <- function(seu, cache_path = NULL,
                                   sqlite_path = "batch_hashes.sqlite") {
  score_cols <- c("hypoxia", "MT", "hypoxia_score")
  cache_key  <- if (!is.null(cache_path) && length(cache_path) == 1 &&
                    !is.na(cache_path)) cache_path else NULL
  sample_id  <- stringr::str_extract(cache_key %||% NA_character_, "SR[RX][0-9]+")

  if (!all(score_cols %in% colnames(seu@meta.data)) && !is.null(cache_key)) {
    cached <- read_cell_scores_from_db(cache_key, cells = colnames(seu),
                                       sqlite_path = sqlite_path)
    if (!is.null(cached)) {
      for (cl in score_cols) seu@meta.data[[cl]] <- cached[[cl]]
      message("hypoxia / mito scores read from cell_scores cache for ", cache_key)
    }
  }

  if (!all(score_cols %in% colnames(seu@meta.data))) {
    seu <- tryCatch(add_hypoxia_score(seu), error = function(e) {
      message("add_hypoxia_score failed (", conditionMessage(e),
              "); heatmap will omit the hypoxia / mito annotations.")
      seu
    })
    if (all(score_cols %in% colnames(seu@meta.data)) && !is.null(cache_key)) {
      tryCatch(
        save_cell_scores_to_db(cache_key, sample_id,
                               seu@meta.data[, score_cols, drop = FALSE],
                               sqlite_path = sqlite_path),
        error = function(e)
          message("could not cache hypoxia scores: ", conditionMessage(e)))
    }
  }

  if ("MT" %in% colnames(seu@meta.data)) seu$mito_score <- -seu$MT
  seu
}

#' Two-clone SCNA marker-heatmap collages across a resolution sweep
#'
#' Restricts a Seurat object to the two clones of an SCNA comparison from
#' `large_clone_comparisons` (the clone that acquired `scna_of_interest` and its
#' immediately preceding clone) and emits a marker-heatmap + phase-scatter collage
#' at each requested resolution.
#'
#' The object is restricted to the two compared clones FIRST, and the PCA, SNN
#' graph, and clusters are then recomputed on that subset -- so the clustering
#' reflects structure among the cells actually under analysis rather than
#' structure of the whole low-hypoxia population. Cluster order, phase labels, and
#' marker-gene rows are likewise derived on the subset inside
#' [plot_seu_marker_heatmap()].
#'
#' Consequence: cluster IDs are NOT comparable with the full-population collage,
#' nor across SCNAs for the same sample -- each two-clone collage is its own
#' re-analysis. (This replaced an earlier "lock to full" behaviour, where the
#' persisted `<assay>_snn_res.<r>` columns were read as-is and the panels were
#' merely restricted to the two clones at the end, making the collage a true zoom
#' of the full one. If you need that view back, [plot_seu_marker_heatmap()] still
#' accepts `display_cells`, which is what implemented it.)
#'
#' Because the clusters are computed here, any requested resolution works --
#' nothing depends on which `<assay>_snn_res.<r>` columns the hypoxia split
#' happened to persist. The default sweep (0.2..0.8) still mirrors the full
#' low-hypoxia sweep so every two-clone panel has a same-resolution twin.
#'
#' Output naming follows [plot_seu_marker_heatmap()]'s `label`, e.g.
#' `results/<SRX>_hypoxia_low_seu.rds__1q_res0.2_heatmap_phase_scatter_patchwork.pdf`.
#'
#' @param seu_path Path to a Seurat `.rds` carrying `clone_opt` metadata.
#' @param scna_of_interest SCNA tag matched against comparison names, e.g.
#'   "1q", "2p", "16q" (matches "3_v_2_1q+", "2_v_1_16q-", ...).
#' @param large_clone_comparisons The parsed `large_clone_comparisons.yaml` list.
#' @param resolutions Resolution vector (default `seq(0.2, 1.2, 0.2)`).
#' @param nb_paths Numbat RDS paths for the clone-tree panel; `NULL` (default)
#'   omits it -- a two-clone tree is uninformative and the tree is the fragile /
#'   expensive panel.
#' @param clone_simplifications Passed through to [plot_seu_marker_heatmap()].
#' @param assay Assay whose `<assay>_snn_res.<r>` columns are used (default "SCT").
#' @param bar_signif Mark each cluster bar with the significance of its
#'   SCNA-status composition versus all other cells (Fisher's exact, BH-adjusted
#'   within the panel). Default `TRUE` here -- "is this cluster enriched for the
#'   clone that acquired the SCNA" is the question these collages exist to answer.
#'   The per-cluster q-values are also written to
#'   `results/<basename>_<scna>_res<r>_bar_enrichment.csv`.
#' @param bar_signif_min_cells Clusters smaller than this are not tested; their
#'   axis label reads `(n<min)` rather than silently going unmarked (default 20).
#' @param score_annotations Continuous per-cell metadata columns to draw as
#'   heatmap column annotations beside the cell-cycle scores, e.g.
#'   `c("hypoxia_score", "mito_score")`. Missing columns are computed via
#'   [.ensure_hypoxia_scores()] on the full object before the two-clone subset.
#'   `NULL` (default) keeps the cell-cycle-only annotation.
#' @param read_depth If `TRUE`, add a band with the phase facets and a UMAP
#'   colored by `nCount_gene` (see [plot_seu_marker_heatmap()]).
#' @param .comparison Internal. Restricts the run to a single named comparison
#'   from `large_clone_comparisons` instead of looking one up by SCNA. Set by the
#'   recursive call the function makes when a sample has more than one comparison
#'   matching `scna_of_interest`; not meant to be passed by callers.
#' @param .label_tag Internal. Clone-pair tag (e.g. `"4v3"`) appended to the SCNA
#'   in the output filename, so the per-comparison collage sets of such a sample
#'   do not overwrite each other. `NULL` (the single-comparison case) leaves the
#'   filename unchanged.
#' @return Character vector of PDF paths written (`NA_character_` per failed or
#'   skipped resolution). Never errors -- best-effort, like the sibling collage
#'   builders.
#' @export
plot_scna_two_clone_res_collages <- function(seu_path,
                                             scna_of_interest,
                                             large_clone_comparisons,
                                             resolutions = seq(0.2, 0.8, by = 0.2),
                                             nb_paths = NULL,
                                             clone_simplifications = NULL,
                                             assay = "SCT",
                                             bar_signif = TRUE,
                                             bar_signif_min_cells = 20,
                                             score_annotations = NULL,
                                             read_depth = FALSE,
                                             .comparison = NULL,
                                             .label_tag = NULL) {
  if (is.null(seu_path) || length(seu_path) == 0 ||
      is.na(seu_path) || !file.exists(seu_path)) {
    return(NA_character_)
  }
  resolutions <- as.numeric(resolutions)
  sample_id <- stringr::str_extract(seu_path, "SR[RX][0-9]+")

  # Resolve the config key the same way plot_seu_marker_heatmap_by_scna() does:
  # try the filename slug, else fall back to the SRX tumor id.
  slug <- stringr::str_remove(fs::path_file(seu_path), "_filtered_seu.*")
  key  <- if (slug %in% names(large_clone_comparisons)) slug else sample_id
  comps <- names(large_clone_comparisons[[key]])

  # Match the SCNA as a whole TOKEN rather than as a substring. Comparison names
  # are "<N>_v_<M>_<tok>[_<tok>...]" with tokens like "1q+" / "16q-", so a plain
  # str_detect(fixed("1q")) would also fire on a "11q+" or "21q+" comparison, and
  # fixed("6p") on "16p+". No such comparison exists in the config today; this
  # keeps one from silently pulling in the wrong clone pair if one is added.
  .matches_scna <- function(cmp) {
    toks <- stringr::str_split(
      stringr::str_remove(cmp, "^[0-9]+_v_[0-9]+_"), "_")[[1]]
    any(stringr::str_remove(toks, "[+-]$") == scna_of_interest)
  }
  comp <- if (!is.null(.comparison)) .comparison else {
    comps[vapply(comps, .matches_scna, logical(1), USE.NAMES = FALSE)]
  }
  if (length(comp) == 0) {
    message(sample_id, ": no ", scna_of_interest,
            " clone comparison in large_clone_comparisons -> skip")
    return(NA_character_)
  }

  # A sample can acquire the same SCNA independently on two branches -- e.g.
  # SRX10264526 gains 1q in both "2_v_1_1q+_16q-" and "4_v_3_1q+". This used to
  # take the UNION of the clones across every matching comparison, which turned a
  # "two-clone" collage into a four-clone one (2 vs 4 vs 1 vs 3, 11164 cells) and
  # made the acquiring/preceding contrast unreadable. Recurse instead: one
  # strictly two-clone collage set per comparison, with the clone pair in the
  # filename so the sets never collide on disk. Single-comparison samples -- all
  # but one today -- take the path below unchanged and keep their current names.
  if (length(comp) > 1) {
    message(sample_id, " ", scna_of_interest, ": ", length(comp),
            " matching comparisons (", paste(comp, collapse = ", "),
            "); building one two-clone collage set for each")
    return(unlist(purrr::map(comp, function(cmp) {
      plot_scna_two_clone_res_collages(
        seu_path                = seu_path,
        scna_of_interest        = scna_of_interest,
        large_clone_comparisons = large_clone_comparisons,
        resolutions             = resolutions,
        nb_paths                = nb_paths,
        clone_simplifications   = clone_simplifications,
        assay                   = assay,
        bar_signif              = bar_signif,
        bar_signif_min_cells    = bar_signif_min_cells,
        score_annotations       = score_annotations,
        read_depth              = read_depth,
        .comparison             = cmp,
        .label_tag              = stringr::str_replace(
          stringr::str_extract(cmp, "[0-9]+_v_[0-9]+"), "_v_", "v"))
    }), use.names = FALSE))
  }

  # Acquiring clone N and preceding clone M from the `<N>_v_<M>` prefix.
  retained_clones <- comp |>
    stringr::str_extract("[0-9]+_v_[0-9]+") |>
    stringr::str_split("_v_", simplify = TRUE) |>
    as.vector()
  retained_clones <- unique(retained_clones[!is.na(retained_clones) &
                                              retained_clones != ""])
  if (length(retained_clones) < 1) {
    message(sample_id, " ", scna_of_interest,
            ": could not parse retained clones from '",
            paste(comp, collapse = ", "), "' -> skip")
    return(NA_character_)
  }

  # SCNA-of-interest status label per clone for the stacked-bar panel: the
  # acquiring clone N gets the signed SCNA token from the comparison name
  # (e.g. "1q+", "16q-"), the immediately-preceding clone M gets "preceding",
  # each tagged with its numbat clone id -> e.g. "1q+ (clone 2)" /
  # "preceding (clone 1)". `comp` is a single comparison by this point -- samples
  # with several are split into one run each above -- so this loop runs once.
  scna_label_map <- character(0)
  for (cmp in comp) {
    pair <- stringr::str_split(stringr::str_extract(cmp, "[0-9]+_v_[0-9]+"),
                               "_v_", simplify = TRUE)
    if (length(pair) < 2) next
    signed <- stringr::str_remove(cmp, "^[0-9]+_v_[0-9]+_")  # "1q+", "16q-", ...
    scna_label_map[pair[1]] <- glue::glue("{signed} (clone {pair[1]})")
    scna_label_map[pair[2]] <- glue::glue("preceding (clone {pair[2]})")
  }

  seu <- readRDS(seu_path)
  if (assay %in% names(seu@assays)) Seurat::DefaultAssay(seu) <- assay

  if (!"clone_opt" %in% colnames(seu@meta.data)) {
    message(sample_id, ": no clone_opt column -> skip")
    return(NA_character_)
  }

  # Ensure S.Score/G2M.Score exist. The *_filtered_seu.rds objects frequently lack
  # them (only the hypoxia-split *_hypoxia_low_seu.rds objects carry them, which is
  # why the low-hypoxia two-clone collages rendered but the filtered ones failed for
  # every sample except the one that happened to be scored -- FetchData() errors
  # "'G2M.Score', 'S.Score' not found"). Score on the full-gene assay when missing.
  seu <- .ensure_cc_scores(seu)

  # Same for the hypoxia / mitochondrial scores when the caller asked for them as
  # column annotations -- computed on the FULL object, before the two-clone
  # subset, so hypoxia_score's 0..1 rescale spans the sample. Keyed on seu_path,
  # so the sibling SCNA branches and the all-clone builder reuse these numbers
  # rather than rescoring the same object.
  if (length(score_annotations) > 0)
    seu <- .ensure_hypoxia_scores(seu, cache_path = seu_path)

  # Attach the SCNA-of-interest status label the stacked-bar panel groups by
  # (bar_var = "scna_status"). Non-retained clones -> NA (they are not displayed).
  # Levels order the acquiring (signed) label before "preceding".
  scna_lvls <- unique(unname(scna_label_map[order(grepl("^preceding", scna_label_map))]))
  seu@meta.data$scna_status <- factor(
    unname(scna_label_map[as.character(seu@meta.data$clone_opt)]),
    levels = scna_lvls)

  # Restrict to the two compared clones BEFORE any dimensionality reduction, so
  # every downstream step -- PCA, SNN graph, clusters, marker selection, cluster
  # order, phase labels -- is computed on the cells actually under analysis.
  keep <- as.character(seu@meta.data$clone_opt) %in% retained_clones
  n_keep <- sum(keep, na.rm = TRUE)
  if (n_keep < 20) {
    message(sample_id, " ", scna_of_interest, ": only ", n_keep,
            " cells in clones ", paste(retained_clones, collapse = "/"),
            " -> skip")
    return(NA_character_)
  }
  seu <- seu[, colnames(seu)[which(keep)]]
  message(sample_id, " ", scna_of_interest, " two-clone collages (clones ",
          paste(retained_clones, collapse = " vs "), ", ", n_keep,
          " cells) at res ", paste(resolutions, collapse = " "))

  # Fresh PCA + SNN graph on the two-clone subset. npcs and k.param must stay
  # below the cell count or Seurat errors outright on the small subsets these
  # comparisons routinely produce, so both are clamped. On any failure fall back to
  # the persisted (full-population) columns rather than losing the collage --
  # mirrors the guarded recompute in plot_hypoxia_low_res_collages().
  snn_name <- glue::glue("{assay}_snn")
  npcs     <- max(2L, min(30L, ncol(seu) - 1L))
  k_param  <- max(2L, min(20L, ncol(seu) - 1L))
  recomputed <- tryCatch({
    seu <- Seurat::RunPCA(seu, assay = assay, npcs = npcs, verbose = FALSE)
    seu <- Seurat::FindNeighbors(seu, dims = 1:npcs, reduction = "pca",
                                 k.param = k_param,
                                 graph.name = paste0(assay, c("_nn", "_snn")),
                                 verbose = FALSE)
    # Cluster the WHOLE sweep here, not one resolution at a time inside the map:
    # the clustree panel needs every resolution to have been clustered on this
    # same two-clone graph. The persisted <assay>_snn_res.* columns carried over
    # from the parent object describe the full population, so a tree built from
    # them would not describe these cells. Stashed under clustree_res.* because
    # each collage below overwrites SCT_snn_res.0.6 with its own resolution.
    for (r in resolutions) {
      seu <- Seurat::FindClusters(seu, graph.name = snn_name, resolution = r,
                                  verbose = FALSE)
      seu@meta.data[[glue::glue("{assay}_snn_res.{r}")]] <- seu$seurat_clusters
      seu@meta.data[[glue::glue("clustree_res.{r}")]] <- seu$seurat_clusters
    }
    message(sample_id, " ", scna_of_interest, ": recomputed PCA on ", ncol(seu),
            " two-clone cells (npcs ", npcs, ", k ", k_param,
            "); clustered resolutions ", paste(resolutions, collapse = " "),
            " on it")
    TRUE
  }, error = function(e) {
    message("!! ", sample_id, " ", scna_of_interest, ": PCA recompute failed (",
            conditionMessage(e), "); falling back to persisted clusters")
    FALSE
  })

  if (!isTRUE(recomputed)) seu <- .stash_clustree_sweep(seu, assay)

  # Only samples with more than one comparison for this SCNA carry the clone-pair
  # tag (e.g. "1q-4v3"); everywhere else the filename stays exactly as before.
  scna_label <- if (is.null(.label_tag)) scna_of_interest else
    paste0(scna_of_interest, "-", .label_tag)

  purrr::map_chr(resolutions, function(res) {
    tryCatch({
      col <- glue::glue("{assay}_snn_res.{res}")
      s   <- seu
      if (!col %in% colnames(s@meta.data)) {
        message(sample_id, " ", scna_of_interest, ": no ", col,
                " and no usable PCA -> skip res ", res)
        return(NA_character_)
      }
      # dummy_cluster_order()/group.by key on SCT_snn_res.0.6, so copy the
      # requested resolution's clusters into that column.
      s@meta.data[["SCT_snn_res.0.6"]] <- factor(as.character(s@meta.data[[col]]))

      # Temp copy keeps the source basename so plot_seu_marker_heatmap() derives a
      # predictable output name; the SCNA + resolution ride in `label`. The object
      # written here is already the two-clone subset, so no display_cells is
      # needed -- markers, order, and phase are derived from these cells alone.
      tmp <- file.path(tempdir(), basename(seu_path))
      saveRDS(s, tmp)

      # Use the path plot_seu_marker_heatmap actually wrote rather than
      # reconstructing it: for a filtered_seu source basename its internal
      # file_slug strips "_filtered_seu.*", so a reconstructed name would not
      # match (and the collage would be silently dropped from collection).
      out <- plot_seu_marker_heatmap(
        tmp, cluster_order = NULL, nb_paths = nb_paths,
        clone_simplifications = clone_simplifications,
        bar_var = "scna_status",
        bar_signif = bar_signif, bar_signif_min_cells = bar_signif_min_cells,
        score_annotations = score_annotations,
        read_depth = read_depth,
        label = glue::glue("_{scna_label}_res{res}_"))

      if (length(out) != 1 || is.na(out) || !file.exists(out)) {
        message("!! two-clone scna collage produced NO pdf (got '",
                paste(out, collapse = ", "), "')")
        return(NA_character_)
      }
      message("wrote two-clone scna collage ", out)
      as.character(out)
    }, error = function(e) {
      message("!! two-clone scna collage FAILED for ", sample_id, " ",
              scna_of_interest, " res ", res, ": ", conditionMessage(e))
      NA_character_
    })
  })
}
