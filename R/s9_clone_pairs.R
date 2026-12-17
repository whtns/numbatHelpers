# Fig. S9 clone pairs: within-cluster diffex and cross-tumor clone-pair integrations.
#
# An S9 pair is one row of results/fig_s9_t1e5/fig_s9_pages.csv: the clone that acquired an
# RB SCNA (`clone_with`) vs its direct parent (`clone_without`), at one numbat t=1e-5
# iteration. Membership comes from output/numbat_t1e5/<sample>/clone_post_<iteration>.tsv,
# not from the objects' clone_opt (that is the final round only), as in
# src/fig_s9_clone_diffex.R, whose helpers are ported here.
#
# Targets: R/pipeline_targets_s9.R. Method notes: docs/fig_s9_within_cluster_and_integrations.md.

.S9_NONE_TITLE <- "No eligible RB SCNA clone comparison"

.S9_RB_OF <- c("1q+" = "1q+", "1+" = "1q+", "2p+" = "2p+", "2+" = "2p+", "6p+" = "6p+", "6+" = "6p+",
               "16q-" = "16q-", "16-" = "16q-")

# hg38 centromere midpoints (bp), as in src/plot_clone_tree_collage_t1e5.R
.S9_CEN <- c("1" = 123.5, "2" = 93.1, "3" = 92.2, "4" = 50.7, "5" = 48.3, "6" = 59.2, "7" = 59.8,
             "8" = 45.0, "9" = 44.4, "10" = 40.6, "11" = 52.7, "12" = 35.6, "13" = 17.0, "14" = 17.1,
             "15" = 18.4, "16" = 37.3, "17" = 24.9, "18" = 18.2, "19" = 25.9, "20" = 28.2,
             "21" = 11.9, "22" = 14.0) * 1e6

.S9_SCNA_TOKEN <- c("1q+" = "1q", "2p+" = "2p", "6p+" = "6p", "16q-" = "16q")
# sample IDs: SRA experiments, and merged technical replicates named after the patient (issue #67)
.S9_SAMPLE_RE <- "SR[RX][0-9]+|wu_RB[0-9]+"
# Integration settings that differ from the default (CCA anchors, 30 dims), by group_id. Kept here, not in
# the target's command or the group rows: either would invalidate every integration branch. After editing,
# invalidate the listed groups' s9_integrated_seu branches by hand.
# page_16q_vs_diploid (issue #67): at CCA/30 dims SRX11133594 formed its own clusters (72% of its cells);
# RPCA/20 dims mixes the three tumors (0% private) and keeps the cis metallothionein decrease
# (src/dev/s9_16q_diploid_tuning.R, results/fig_s9_t1e5/integrated/16q_diploid_tuning.csv).
.S9_INTEGRATION_SETTINGS <- list(
  page_16q_vs_diploid = list(reduction = "rpca", dims = 20L)
)

#' File-name slug of an S9 page title (same as the S9 builder, so names line up)
#' @param x Page title(s)
#' @return Character
#' @export
s9_slug <- function(x) {
  x |>
    stringr::str_replace_all("[+\u2212-]", "") |>
    stringr::str_replace_all("[(),]", "") |>
    stringr::str_squish() |>
    stringr::str_replace_all(" ", "_") |>
    stringr::str_replace_all("co_acquired|coacquired", "coacq") |>
    tolower()
}

#' Read the Fig. S9 clone pairs
#'
#' @param pages_csv results/fig_s9_t1e5/fig_s9_pages.csv
#' @param seu_dir Directory of the <sample>_filtered_seu.rds objects
#' @param nb_dir numbat t=1e-5 output directory
#' @return One row per S9 panel, with clone_with, clone_without, key, n_scna, seu_path,
#'   clone_post and joint_post paths
#' @export
read_s9_pairs <- function(pages_csv, seu_dir = "output/seurat", nb_dir = "output/numbat_t1e5") {
  readr::read_csv(pages_csv, show_col_types = FALSE) |>
    dplyr::filter(page != .S9_NONE_TITLE, !is.na(pair)) |>
    dplyr::mutate(
      iteration = as.integer(iteration),
      clone_with = as.integer(stringr::str_extract(pair, "^[0-9]+")),
      clone_without = as.integer(stringr::str_extract(pair, "[0-9]+$")),
      key = sprintf("%s_it%d_%s", sample, iteration, pair),
      n_scna = lengths(stringr::str_split(acquired, ";")),
      seu_path = file.path(seu_dir, paste0(sample, "_filtered_seu.rds")),
      clone_post = file.path(nb_dir, sample, sprintf("clone_post_%d.tsv", iteration)),
      joint_post = file.path(nb_dir, sample, sprintf("joint_post_%d.tsv", iteration))
    ) |>
    (\(d) {
      no_seu <- !file.exists(d$seu_path)
      if (any(no_seu)) message("no filtered object, left out: ", paste(unique(d$sample[no_seu]), collapse = ", "))
      d[!no_seu, ]
    })()
}

#' Read S9 pairs of merged technical replicates (issue #67)
#'
#' A tumor sequenced as two captures can be analysed as one sample from a joint numbat run
#' (slurm/numbat/run_numbat_merged_replicates.sbatch) and a merged filtered object
#' (src/utils/build_merged_filtered_seu.R). Its pairs are listed in their own CSV: the columns of
#' fig_s9_pages.csv plus `nb_dir`, the joint run's numbat directory (clone_post / joint_post).
#' @param csv data/s9_merged_pairs.csv
#' @param like Output of read_s9_pairs(): the result gets its columns, in its order and types, so
#'   that binding the two leaves the other rows' data (and cached branches) unchanged
#' @param seu_dir Directory of <sample>_filtered_seu.rds
#' @return Rows like `like`
#' @export
read_s9_merged_pairs <- function(csv, like, seu_dir = "output/seurat") {
  m <- readr::read_csv(csv, show_col_types = FALSE, col_types = readr::cols(.default = "c"))
  derived <- c("clone_with", "clone_without", "key", "n_scna", "seu_path", "clone_post", "joint_post")
  miss <- setdiff(c("nb_dir", setdiff(names(like), derived)), names(m))
  if (length(miss)) stop(csv, ": missing columns ", paste(miss, collapse = ", "))
  m <- m |>
    dplyr::mutate(
      iteration = as.integer(iteration),
      clone_with = as.integer(stringr::str_extract(pair, "^[0-9]+")),
      clone_without = as.integer(stringr::str_extract(pair, "[0-9]+$")),
      key = sprintf("%s_it%d_%s", sample, iteration, pair),
      n_scna = lengths(stringr::str_split(acquired, ";")),
      seu_path = file.path(seu_dir, paste0(sample, "_filtered_seu.rds")),
      clone_post = file.path(nb_dir, sprintf("clone_post_%d.tsv", iteration)),
      joint_post = file.path(nb_dir, sprintf("joint_post_%d.tsv", iteration)))
  for (nm in names(like)) m[[nm]] <- methods::as(m[[nm]], class(like[[nm]])[1])
  m[names(like)]
}

#' Input files of the S9 pairs (for file tracking)
#' @param pairs Output of read_s9_pairs()
#' @return Unique paths: filtered objects, clone_post and joint_post files
#' @export
s9_input_paths <- function(pairs) {
  p <- unique(c(pairs$seu_path, pairs$clone_post, pairs$joint_post))
  missing <- p[!file.exists(p)]
  if (length(missing)) stop("missing S9 inputs: ", paste(missing, collapse = ", "))
  p
}

# A filtered object ready for S9 tests: assay gene, normalized, filter_keep FALSE dropped
.s9_read_seu <- function(seu_path) {
  sid <- stringr::str_extract(basename(seu_path), .S9_SAMPLE_RE)
  seu <- readRDS(seu_path)
  Seurat::DefaultAssay(seu) <- "gene"
  if (inherits(seu[["gene"]], "Assay5") && length(SeuratObject::Layers(seu[["gene"]], search = "counts")) > 1)
    seu[["gene"]] <- SeuratObject::JoinLayers(seu[["gene"]])
  if (!"data" %in% SeuratObject::Layers(seu[["gene"]]) ||
      sum(SeuratObject::LayerData(seu, assay = "gene", layer = "data")[, 1:min(50, ncol(seu))]) == 0) {
    message(sid, ": gene assay has no normalized data; running NormalizeData")
    seu <- Seurat::NormalizeData(seu, assay = "gene", verbose = FALSE)
  }
  if ("filter_keep" %in% colnames(seu@meta.data) && is.logical(seu$filter_keep) &&
      any(!seu$filter_keep, na.rm = TRUE)) {
    message(sid, ": dropping ", sum(!seu$filter_keep, na.rm = TRUE), " cells with filter_keep FALSE")
    seu <- seu[, which(seu$filter_keep)]
  }
  seu
}

#' Assign cells to the two clones of an S9 pair
#'
#' @param cells Cell barcodes (colnames of the filtered object)
#' @param clone_post clone_post_<iteration>.tsv of the pair's iteration
#' @param with,without Clone numbers
#' @return Character vector along `cells`: "with", "without" or NA
#' @export
s9_cell_groups <- function(cells, clone_post, with, without) {
  cp <- readr::read_tsv(clone_post, show_col_types = FALSE, col_select = c("cell", "clone_opt"))
  grp <- cp$clone_opt[match(cells, cp$cell)]
  dplyr::case_when(grp == with ~ "with", grp == without ~ "without")
}

#' Segments that differ between the two clones of an S9 pair, with arm-level labels
#'
#' Port of differing_segments() in src/fig_s9_clone_diffex.R.
#' @param clone_post,joint_post numbat files of the pair's iteration
#' @param with,without Clone numbers
#' @return tibble seg, CHROM, seg_start, seg_end, cnv_state, label ("1q+", "7+"), rb
#' @export
s9_differing_segments <- function(clone_post, joint_post, with, without) {
  cp <- readr::read_tsv(clone_post, show_col_types = FALSE, col_types = readr::cols(.default = "c"))
  gt <- function(k) {
    g <- unique(cp$GT_opt[cp$clone_opt == as.character(k)])
    stopifnot(length(g) == 1)
    s <- stringr::str_split(tidyr::replace_na(g, ""), ",")[[1]]
    s[s != ""]
  }
  # no without clone (composite diploid reference, issue #64): every segment of the with clone
  segs <- if (is.na(without)) gt(with) else union(setdiff(gt(with), gt(without)), setdiff(gt(without), gt(with)))
  jp <- data.table::fread(joint_post, select = c("seg", "CHROM", "seg_start", "seg_end", "cnv_state")) |>
    tibble::as_tibble() |>
    dplyr::distinct(seg, .keep_all = TRUE)
  jp |>
    dplyr::filter(seg %in% segs) |>
    dplyr::mutate(
      # whole chromosome only when >= 80% of both arms is covered (issue #64)
      label = scna_arm_label(CHROM, seg_start, seg_end, cnv_state, loh_label = " loh"),
      rb = unname(.S9_RB_OF[label])
    ) |>
    dplyr::select(seg, CHROM, seg_start, seg_end, cnv_state, label, rb)
}

#' Locate genes relative to an S9 pair's differing segments
#'
#' Port of locate_genes() in src/fig_s9_clone_diffex.R.
#' @param symbols Gene symbols
#' @param segs Output of s9_differing_segments()
#' @param acquired Acquired RB SCNAs, e.g. c("1q+", "16q-")
#' @return tibble symbol, chr, start, end, location (cis / edge_other / trans / unmapped; unmapped = no
#'   grch38 coordinates, so neither cis nor trans)
#' @export
s9_locate_genes <- function(symbols, segs, acquired) {
  genes <- annotables::grch38 |>
    dplyr::filter(symbol %in% symbols, chr %in% c(1:22, "X", "Y")) |>
    dplyr::distinct(symbol, .keep_all = TRUE) |>
    dplyr::select(symbol, chr, start, end)
  hit <- function(s) {
    if (nrow(s) == 0) return(character())
    genes |>
      dplyr::inner_join(s, by = c(chr = "CHROM"), relationship = "many-to-many") |>
      dplyr::filter(start <= seg_end, end >= seg_start) |>
      dplyr::pull(symbol) |>
      unique()
  }
  segs <- dplyr::mutate(segs, CHROM = as.character(CHROM))
  cis <- hit(dplyr::filter(segs, rb %in% acquired))
  other <- setdiff(hit(dplyr::filter(segs, !rb %in% acquired | is.na(rb))), cis)
  tibble::tibble(symbol = symbols) |>
    dplyr::left_join(genes, by = "symbol") |>
    dplyr::mutate(location = dplyr::case_when(is.na(chr) ~ "unmapped", symbol %in% cis ~ "cis",
                                              symbol %in% other ~ "edge_other", TRUE ~ "trans"))
}

# Wilcoxon with vs without on the cells of `seu` (assay gene), as the whole-sample S9 test
.s9_wilcox <- function(seu, group_col = "s9_group") {
  Seurat::FindMarkers(seu, ident.1 = "with", ident.2 = "without", group.by = group_col,
                      assay = "gene", test.use = "wilcox", logfc.threshold = 0, min.pct = 0.05,
                      verbose = FALSE) |>
    tibble::rownames_to_column("symbol") |>
    tibble::as_tibble()
}

# Cells per cluster x group, and whether the cluster is tested
.s9_counts <- function(md, by, min_cells) {
  md |>
    dplyr::filter(!is.na(s9_group)) |>
    dplyr::count(dplyr::across(dplyr::all_of(by)), s9_group) |>
    tidyr::pivot_wider(names_from = s9_group, values_from = n, values_fill = 0) |>
    (\(d) { for (g in c("with", "without")) if (!g %in% names(d)) d[[g]] <- 0L; d })() |>
    dplyr::rename(cells_with = with, cells_without = without) |>
    dplyr::mutate(tested = cells_with >= min_cells & cells_without >= min_cells)
}

#' Within-cluster diffex of every S9 pair of one tumor
#'
#' Clusters are `resolution` of the filtered object, phase-labelled with
#' assign_auto_phase_clusters(). In each cluster where both clones have at least
#' `min_cells` cells, the clone with the SCNA is tested against its comparison clone
#' (Wilcoxon, assay gene, logfc.threshold 0, min.pct 0.05, as the whole-sample S9 diffex).
#'
#' @param pairs Rows of read_s9_pairs() for one sample
#' @param resolution Cluster column (default SCT_snn_res.0.4)
#' @param min_cells Minimum cells per clone in a cluster
#' @param out_dir Output directory
#' @return Paths: per pair, the diffex CSV (<key>.csv) and the cell-count CSV (<key>_counts.csv)
#' @export
s9_within_cluster_diffex <- function(pairs, resolution = "SCT_snn_res.0.4", min_cells = 20,
                                     out_dir = "results/fig_s9_t1e5/cluster_diffex", recluster_missing = FALSE) {
  sid <- unique(pairs$sample)
  stopifnot(length(sid) == 1)
  pairs <- dplyr::distinct(pairs, key, .keep_all = TRUE)
  dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
  seu <- .s9_read_seu(pairs$seu_path[1])
  if (!resolution %in% colnames(seu@meta.data)) {
    if (!recluster_missing) stop(sid, ": no ", resolution, " in ", pairs$seu_path[1])
    seu <- .s9_add_resolution(seu, resolution)
  }
  # the filtered objects carry no Phase / S.Score (filtered_seus_with_phase is a separate
  # target); without them every cluster is labelled "other"
  if (!all(c("Phase", "S.Score", "G2M.Score") %in% colnames(seu@meta.data)) || all(is.na(seu$Phase))) {
    message(sid, ": scoring cell cycle on the gene assay")
    seu <- Seurat::CellCycleScoring(seu, s.features = Seurat::cc.genes.updated.2019$s.genes,
                                    g2m.features = Seurat::cc.genes.updated.2019$g2m.genes)
  }
  seu <- assign_auto_phase_clusters(seu, resolution)
  paths <- character()
  for (i in seq_len(nrow(pairs))) {
    r <- pairs[i, ]
    seu$s9_group <- s9_cell_groups(colnames(seu), r$clone_post, r$clone_with, r$clone_without)
    counts <- .s9_counts(seu@meta.data, c("clusters", "phase_level"), min_cells) |>
      dplyr::mutate(sample = sid, key = r$key, page = r$page, resolution = resolution,
                    error = NA_character_)
    message(sprintf("%s: %d with, %d without; %d of %d clusters tested", r$key,
                    sum(counts$cells_with), sum(counts$cells_without), sum(counts$tested), nrow(counts)))
    segs <- s9_differing_segments(r$clone_post, r$joint_post, r$clone_with, r$clone_without)
    acq <- stringr::str_split(r$acquired, ";")[[1]]
    if (!any(segs$rb %in% acq)) message("  WARNING: no differing segment maps to ", r$acquired)
    de <- list()
    for (cl in as.character(counts$clusters[counts$tested])) {
      res <- tryCatch(.s9_wilcox(seu[, which(seu$clusters == cl & !is.na(seu$s9_group))]),
                      error = function(e) conditionMessage(e))
      if (is.character(res)) {
        message("  ", cl, ": FindMarkers failed: ", res)
        counts$error[as.character(counts$clusters) == cl] <- res
        next
      }
      de[[cl]] <- res
    }
    de <- dplyr::bind_rows(de, .id = "clusters")
    if (nrow(de) > 0) {
      de <- de |>
        dplyr::left_join(s9_locate_genes(unique(de$symbol), segs, acq), by = "symbol") |>
        dplyr::left_join(dplyr::mutate(counts, clusters = as.character(clusters)) |>
                           dplyr::select(clusters, phase_level, cells_with, cells_without), by = "clusters")
    }
    de <- dplyr::mutate(de, sample = sid, iteration = r$iteration, pair = r$pair, acquired = r$acquired,
                        page = r$page, key = r$key, resolution = resolution,
                        cis_segments = paste(segs$seg[segs$rb %in% acq], collapse = ","),
                        edge_other = paste(segs$label[!segs$rb %in% acq | is.na(segs$rb)], collapse = ","))
    p_de <- file.path(out_dir, paste0(r$key, ".csv"))
    p_n <- file.path(out_dir, paste0(r$key, "_counts.csv"))
    readr::write_csv(de, p_de)
    readr::write_csv(counts, p_n)
    paths <- c(paths, p_de, p_n)
  }
  paths
}

# Cluster `seu` at a resolution it lacks ("<graph>_res.<r>", e.g. SCT_snn_res.0.6) on its SNN graph,
# building the graph from the PCA (dims 1:30) if needed (issue #61)
.s9_add_resolution <- function(seu, resolution) {
  gname <- sub("_res\\..*$", "", resolution)
  r <- as.numeric(sub("^.*_res\\.", "", resolution))
  message("clustering at ", resolution, " (not stored in the object)")
  if (!gname %in% names(seu@graphs)) {
    seu <- Seurat::FindNeighbors(seu, reduction = "pca", dims = 1:30, verbose = FALSE,
                                 graph.name = c(sub("_snn$", "_nn", gname), gname))
  }
  seu <- Seurat::FindClusters(seu, graph.name = gname, resolution = r, verbose = FALSE)
  # Seurat names the column with R's number formatting (res 1.0 -> "<graph>_res.1")
  made <- paste0(gname, "_res.", r)
  if (!resolution %in% colnames(seu@meta.data) && made %in% colnames(seu@meta.data))
    seu@meta.data[[resolution]] <- seu@meta.data[[made]]
  stopifnot(resolution %in% colnames(seu@meta.data))
  seu
}

#' Patient of each sample (issue #63)
#'
#' Samples from one person (technical replicates, or a tumor and a "normal tissue" sample that
#' carries the same tumor clones) were found by germline het-site overlap
#' (src/sample_genotype_concordance.py; docs/sample_identity.md) and listed in `patient_map`.
#' @param samples Sample IDs
#' @param patient_map CSV with columns sample, patient; NULL or a missing file = no merging
#' @return The patient ID of each sample; the sample ID itself when it is not in the map
#' @export
s9_patient_of <- function(samples, patient_map = "data/same_patient.csv") {
  samples <- as.character(samples)
  if (is.null(patient_map) || !file.exists(patient_map)) return(samples)
  m <- readr::read_csv(patient_map, show_col_types = FALSE, col_types = readr::cols(.default = "c"))
  stopifnot(all(c("sample", "patient") %in% names(m)), !anyDuplicated(m$sample))
  out <- m$patient[match(samples, m$sample)]
  ifelse(is.na(out), samples, out)
}

# Tumor label per sample within one set of samples (one integration group): samples of one
# patient share the label "<sample>+<sample>", the others keep their sample ID
.s9_tumor_labels <- function(samples, patient_map) {
  samples <- as.character(samples)
  pat <- s9_patient_of(samples, patient_map)
  lab <- tapply(samples, pat, function(s) paste(sort(unique(s)), collapse = "+"))
  rlang::set_names(unname(lab[pat]), samples)
}

#' Non-RB SCNAs that differ between the two clones of each S9 pair (issue #64)
#'
#' A pair is "complex" when its clones also differ by non-focal non-RB SCNAs on several
#' chromosomes. Counted: segments of `segs` (s9_differing_segments()) that are not an RB SCNA,
#' are >= `min_mb` long and lie on a chromosome other than those of the acquired RB SCNAs (a 16p
#' loss next to a 16q loss, or 2q+ next to 2p+, is the same chromosome event). Shorter non-RB
#' segments are listed as focal caveats. A pair with no without clone (clone_without NA, composite
#' diploid reference) is compared with the root: every segment of the with clone counts.
#' @param pairs Output of read_s9_pairs() (or rows with sample, iteration, clone_with, clone_without,
#'   acquired, key, clone_post, joint_post)
#' @param min_mb Minimum non-focal length (Mb)
#' @return tibble key, n_nonrb_chroms, nonrb_events, nonrb_focal
#' @export
s9_pair_complexity <- function(pairs, min_mb = 15) {
  rb_chrom <- c("1q+" = "1", "2p+" = "2", "6p+" = "6", "16q-" = "16")
  u <- dplyr::distinct(pairs, key, .keep_all = TRUE)
  purrr::pmap_dfr(list(u$key, u$clone_post, u$joint_post, u$clone_with, u$clone_without, u$acquired),
                  function(key, cp, jp, w, wo, acq) {
    segs <- s9_differing_segments(cp, jp, w, wo)
    own <- unname(rb_chrom[stringr::str_split(acq, ";")[[1]]])
    nr <- dplyr::filter(segs, is.na(rb), !as.character(CHROM) %in% own)
    big <- dplyr::filter(nr, seg_end - seg_start >= min_mb * 1e6)
    small <- dplyr::filter(nr, seg_end - seg_start < min_mb * 1e6)
    fmt <- function(d) if (nrow(d)) paste(unique(sprintf("%s (%.0f-%.0f Mb)", d$label, d$seg_start / 1e6, d$seg_end / 1e6)),
                                         collapse = "; ") else ""
    tibble::tibble(key = key, n_nonrb_chroms = dplyr::n_distinct(big$CHROM),
                   nonrb_events = fmt(big), nonrb_focal = fmt(small))
  })
}

#' Integration groups of S9 pairs
#'
#' Two kinds, one pair per tumor in each:
#' - `page_<slug>`: an S9 page with at least `min_tumors` tumors;
#' - `alone_<scna>`: every pair that acquires that RB SCNA without another RB SCNA,
#'   whatever the background.
#' A tumor with several pairs in a group keeps the one with adjusted == FALSE, then the
#' later iteration. `expect_iteration` asserts that choice for named samples.
#' Samples of one patient (`patient_map`, e.g. technical replicates; issue #63) keep one pair
#' each but count once towards `min_tumors`; s9_integrated_cluster_diffex() then treats them
#' as one tumor. The returned columns are unchanged, so groups whose membership did not change
#' keep their cached integrations.
#'
#' @param pairs Output of read_s9_pairs()
#' @param min_tumors Minimum tumors (patients) per group
#' @param min_cells Minimum filtered cells per clone (pages csv n_with_filt/n_without_filt)
#' @param expect_iteration Named integer: sample -> iteration it must resolve to
#' @param patient_map CSV with columns sample, patient (data/same_patient.csv); NULL = every
#'   sample its own patient
#' @param max_nonrb_chroms Pairs whose clones differ by non-focal non-RB SCNAs on more chromosomes
#'   than this are left out of every group (issue #64; s9_pair_complexity()). NA = no rule. Endpoint
#'   pairs (`extra_pairs`) are exempt; their non-RB events are listed as caveats on the pages.
#' @param complexity_out CSV path for the per-pair complexity table (NULL = not written). Kept out of
#'   the returned columns so groups whose membership is unchanged keep their cached integrations.
#' @param extra_pairs Endpoint pairs (initial vs final clone, issue #64): rows like `pairs` plus
#'   `route`; clone_without NA = composite diploid reference. Grouped as `endpoint_<token>` (all
#'   routes) and `endpoint_<token>_<route>` (routes with >= min_tumors patients).
#' @param drop_samples Samples left out of every integration group (their pairs keep their
#'   within-tumor pages), e.g. technical replicates replaced by a merged sample (issue #67)
#' @param variants Extra groups made from an `alone_*` group with some samples left out (issue #67:
#'   1q+ alone without SRX10264524). A named list; each element is list(from = "<alone group_id>",
#'   drop = <sample IDs>, label = <group label>); the name is the new group_id. The source group is
#'   kept as it is. Name variants so they sort after every other group_id (e.g. "variant_1q_no524"):
#'   tarchetypes::tar_group_by() numbers groups alphabetically, so an id in the middle shifts the
#'   other groups' tar_group and re-runs their integrations.
#' @return Pair rows with group_id, group_label, group_kind
#' @export
make_s9_integration_groups <- function(pairs, min_tumors = 2, min_cells = 20,
                                       expect_iteration = c(SRX11133592 = 2L),
                                       patient_map = "data/same_patient.csv",
                                       max_nonrb_chroms = 1, complexity_out = NULL,
                                       extra_pairs = NULL, variants = NULL, drop_samples = NULL) {
  if (length(drop_samples)) {
    message("integration groups: left out (drop_samples): ",
            paste(intersect(drop_samples, c(pairs$sample, extra_pairs$sample)), collapse = ", "))
    pairs <- pairs[!pairs$sample %in% drop_samples, ]
    # endpoint pairs too (issue #71: SRX14116945 out of endpoint_1q16q / _a)
    if (!is.null(extra_pairs)) extra_pairs <- extra_pairs[!extra_pairs$sample %in% drop_samples, ]
  }
  # Pairs whose clones have < min_cells filtered cells (fig_s9_pages.csv n_*_filt) would be
  # dropped by integrate_s9_group(); drop them here so a group left with one tumor is skipped
  # instead of stopping the build (e.g. 6p+ vs diploid: SRX10831286 diploid clone, 19 cells).
  if (all(c("n_with_filt", "n_without_filt") %in% names(pairs))) {
    small <- !is.na(pairs$n_with_filt) & !is.na(pairs$n_without_filt) &
      (pairs$n_with_filt < min_cells | pairs$n_without_filt < min_cells)
    if (any(small)) message("integration groups: left out (< ", min_cells, " filtered cells in a clone): ",
                            paste(pairs$key[small], collapse = ", "))
    pairs <- pairs[!small, ]
  }
  # complexity rule (issue #64): too many co-acquired non-RB SCNAs -> left out of every group
  if (!is.na(max_nonrb_chroms) && nrow(pairs)) {
    cx <- s9_pair_complexity(dplyr::bind_rows(pairs, extra_pairs))
    if (!is.null(complexity_out)) {
      dir.create(dirname(complexity_out), recursive = TRUE, showWarnings = FALSE)
      readr::write_csv(dplyr::mutate(cx, endpoint = key %in% extra_pairs$key,
                                     excluded = n_nonrb_chroms > max_nonrb_chroms & !endpoint), complexity_out)
    }
    # endpoint pairs are exempt (user decision 2026-12-12): compared with the initial clone they carry every
    # non-RB event on the path; those are listed as caveats on the page instead
    bad <- cx$key[cx$n_nonrb_chroms > max_nonrb_chroms & !cx$key %in% extra_pairs$key]
    if (length(bad)) message("integration groups: left out (non-RB SCNAs on > ", max_nonrb_chroms,
                             " chromosomes): ", paste(bad, collapse = ", "))
    pairs <- pairs[!pairs$key %in% bad, ]
  }
  pick_one <- function(d) {
    d |>
      dplyr::group_by(group_id, sample) |>
      dplyr::arrange(adjusted, dplyr::desc(iteration), .by_group = TRUE) |>
      dplyr::slice(1) |>
      dplyr::ungroup()
  }
  pages <- pairs |>
    dplyr::mutate(group_id = paste0("page_", s9_slug(page)), group_label = page, group_kind = "page")
  alone <- purrr::imap_dfr(.S9_SCNA_TOKEN, function(tok, scna) {
    pairs |>
      dplyr::filter(acquired == scna) |>
      dplyr::mutate(group_id = paste0("alone_", tok),
                    group_label = paste0(sub("-$", "\u2212", scna), " alone (not co-acquired with another RB SCNA)"),
                    group_kind = "alone")
  })
  variant <- purrr::imap_dfr(variants %||% list(), function(v, vid) {
    src <- dplyr::filter(alone, group_id == v$from)
    if (nrow(src) == 0) stop("variant ", vid, ": no group ", v$from)
    miss <- setdiff(v$drop, src$sample)
    if (length(miss)) stop("variant ", vid, ": not in ", v$from, ": ", paste(miss, collapse = ", "))
    dplyr::filter(src, !sample %in% v$drop) |>
      dplyr::mutate(group_id = vid, group_label = v$label, group_kind = "alone_variant")
  })
  endpoint <- NULL
  if (!is.null(extra_pairs) && nrow(extra_pairs)) {
    tok <- paste(.S9_SCNA_TOKEN[stringr::str_split(extra_pairs$acquired[1], ";")[[1]]], collapse = "")
    lab <- paste(sub("-$", "\u2212", stringr::str_split(extra_pairs$acquired[1], ";")[[1]]), collapse = " and ")
    all_routes <- dplyr::mutate(extra_pairs, group_id = paste0("endpoint_", tok),
                                group_label = paste0("final ", lab, " clone vs initial clone (all routes)"),
                                group_kind = "endpoint")
    per_route <- dplyr::mutate(extra_pairs, group_id = paste0("endpoint_", tok, "_", route),
                               group_label = paste0("final ", lab, " clone vs initial clone, route ", route),
                               group_kind = "endpoint")
    # the route goes into `page` (shown per tumor on the pages); other extra columns are dropped so the
    # page_* / alone_* rows keep their columns, hence their cached integrations
    endpoint <- dplyr::bind_rows(all_routes, per_route) |>
      dplyr::mutate(page = paste0(page, ", route ", route)) |>
      dplyr::select(dplyr::any_of(c(names(pairs), "group_id", "group_label", "group_kind")))
  }
  groups <- dplyr::bind_rows(pages, alone, variant, endpoint) |>
    pick_one() |>
    dplyr::mutate(.patient = s9_patient_of(sample, patient_map)) |>
    dplyr::group_by(group_id) |>
    dplyr::filter(dplyr::n_distinct(.patient) >= min_tumors) |>
    dplyr::ungroup() |>
    dplyr::select(-.patient) |>
    dplyr::arrange(group_kind != "page", group_id, sample)
  stopifnot(!anyDuplicated(groups[c("group_id", "sample")]))
  for (s in names(expect_iteration)) {
    got <- groups$iteration[groups$sample == s]
    if (length(got) && any(got != expect_iteration[[s]]))
      stop(s, " resolved to iteration ", paste(unique(got), collapse = "/"), ", expected ", expect_iteration[[s]])
  }
  groups
}

# CCA integration as seuratTools::seurat_integrate(): per-batch preprocessing, small batches
# merged, FindIntegrationAnchors(dims 1:30, k.filter 50), IntegrateData at k.weight =
# min(smallest batch - 15, 100). One difference: when IntegrateData fails (too few anchor cells
# in a small tumor; e.g. page_1q_over_2p_6p, 113 anchors, SRX10031194 375 cells) it retries at
# a lower k.weight instead of falling back to harmony (not installed). The first attempt is
# identical, so integrations that succeed in seuratTools come out the same.
.s9_integrate_cca <- function(seus, k_weights = c(50, 30, 20), reduction = "cca", dims = 30L) {
  seus <- purrr::imap(seus, function(s, nm) {
    s[["gene"]] <- seuratTools::seurat_preprocess(s[["gene"]], scale = TRUE)
    s$batch <- nm
    s
  })
  seus <- seuratTools::merge_small_seus(seus)
  if (length(seus) < 2) stop("fewer than 2 batches left after merging small ones")
  if (reduction == "rpca") {
    # RPCA anchors need a PCA of each batch on the shared anchor features (issue #67)
    feats <- Seurat::SelectIntegrationFeatures(seus, nfeatures = 2000)
    seus <- purrr::map(seus, function(s) Seurat::RunPCA(Seurat::ScaleData(s, features = feats, verbose = FALSE),
                                                        features = feats, verbose = FALSE))
    anchors <- Seurat::FindIntegrationAnchors(object.list = seus, anchor.features = feats, reduction = "rpca",
                                              dims = 1:dims, k.filter = 50)
  } else {
    anchors <- Seurat::FindIntegrationAnchors(object.list = seus, dims = 1:dims, k.filter = 50)
  }
  kw0 <- min(min(sapply(seus, ncol)) - 15, 100)
  res <- NULL
  for (kw in unique(c(kw0, k_weights[k_weights < kw0]))) {
    res <- tryCatch(Seurat::IntegrateData(anchorset = anchors, dims = 1:dims, k.weight = kw),
                    error = function(e) e)
    if (!inherits(res, "error")) break
    message("IntegrateData failed at k.weight ", kw, ": ", conditionMessage(res))
  }
  if (inherits(res, "error")) stop("IntegrateData failed at every k.weight: ", conditionMessage(res))
  if (kw != kw0) message("integrated at k.weight ", kw, " (default ", kw0, " failed)")
  res@misc$s9_k_weight <- kw
  Seurat::Idents(res) <- "batch"
  res[["batch"]] <- Seurat::Idents(res)
  Seurat::DefaultAssay(res) <- "integrated"
  res
}

#' Integrate the S9 clone pairs of one group
#'
#' Each tumor contributes only the cells of its pair's two clones (s9_group = with / without).
#' Same engine as integration_by_scna_clones(): seuratTools::integration_workflow(), then
#' ScaleData, dimension reduction and clustering at 0.2-2.0 on the integrated assay. The gene
#' assay is joined and cell cycle rescored (as annotate_integrated_states()), and `clusters` /
#' `phase_level` come from assign_auto_phase_clusters() at `resolution`.
#'
#' @param group_tbl Rows of make_s9_integration_groups() for one group
#' @param resolution Integrated cluster column to phase-label
#' @param out_dir Output directory
#' @param min_cells Minimum cells per sample to include it.
#' @param composite Composite diploid object (cone diploid cells, `sample_source`), used when no
#'   row of the group has a within-tumor reference (issue #64)
#' @return Path to <group_id>_filtered_seu.rds
#' @details A row with clone_without NA (endpoint route d: no usable diploid clone) contributes only
#'   its with clone. Its reference in s9_integrated_cluster_diffex() is every "without" cell of the
#'   other samples: their own diploid clones when the group has any, else the composite diploid
#'   (minus the group's own tumors), added here as one batch with s9_sample "composite_diploid".
#' @export
integrate_s9_group <- function(group_tbl, resolution = "integrated_snn_res.0.4", min_cells = 20,
                               out_dir = "output/seurat/integrated_s9",
                               composite = "output/seurat/diploid_subsets/diploid_seu_t1e5.rds") {
  gid <- unique(group_tbl$group_id)
  stopifnot(length(gid) == 1, !anyDuplicated(group_tbl$sample))
  message(gid, ": ", paste(sprintf("%s %s", group_tbl$sample, group_tbl$key), collapse = ", "))
  seus <- purrr::map(seq_len(nrow(group_tbl)), function(i) {
    r <- group_tbl[i, ]
    seu <- .s9_read_seu(r$seu_path)
    grp <- s9_cell_groups(colnames(seu), r$clone_post, r$clone_with, r$clone_without)
    seu <- seu[, which(!is.na(grp))]
    seu$s9_group <- grp[!is.na(grp)]
    seu$s9_tumor <- r$sample   # per capture here; s9_integrated_cluster_diffex() merges a patient's samples
    seu$s9_sample <- r$sample
    seu$s9_key <- r$key
    seu$s9_cell <- colnames(seu)
    drop <- grepl("_snn_res\\.", colnames(seu@meta.data)) |
      colnames(seu@meta.data) %in% c("clusters", "phase_level", "seurat_clusters")
    seu@meta.data <- seu@meta.data[, !drop, drop = FALSE]
    n <- c(sum(seu$s9_group == "with"), sum(seu$s9_group == "without"))
    message(sprintf("  %s: %d with, %d without", r$key, n[1], n[2]))
    gc()
    # a pair with almost no cells in one clone breaks IntegrateData (and adds nothing); a row with no
    # without clone (composite reference) needs only the with clone
    if (any(n[if (is.na(r$clone_without)) 1 else 1:2] < min_cells)) {
      message("  dropped: fewer than ", min_cells, " cells in a clone"); return(NULL)
    }
    seu
  }) |>
    rlang::set_names(group_tbl$sample)
  dropped <- names(seus)[purrr::map_lgl(seus, is.null)]
  seus <- purrr::compact(seus)
  no_ref <- group_tbl$sample[is.na(group_tbl$clone_without)]
  if (any(names(seus) %in% no_ref) && all(names(seus) %in% no_ref)) {
    ref <- readRDS(composite)
    ref <- ref[, !ref$sample_source %in% group_tbl$sample]
    for (a in SeuratObject::Assays(ref)) if (inherits(ref[[a]], "Assay5")) ref[[a]] <- SeuratObject::JoinLayers(ref[[a]])
    ref <- SeuratObject::RenameCells(ref, new.names = paste0("ref_", ref$sample_source, "_", colnames(ref)))
    Seurat::DefaultAssay(ref) <- "gene"
    ref <- Seurat::NormalizeData(ref, assay = "gene", verbose = FALSE)
    ref$s9_group <- "without"; ref$s9_tumor <- "composite_diploid"; ref$s9_sample <- "composite_diploid"
    ref$s9_key <- "composite_diploid"; ref$s9_cell <- colnames(ref)
    message("  composite diploid reference: ", ncol(ref), " cells from ",
            paste(unique(ref$sample_source), collapse = ", "))
    seus[["composite_diploid"]] <- ref
  }
  if (length(seus) < 2) stop(gid, ": fewer than 2 tumors with >= ", min_cells, " cells per clone")

  # issue #64, endpoint_1q16q: older objects (SRX10264521/22, v3 assays) carry 33,538 genes against
  # 36,601 elsewhere, and barcodes repeat across captures. IntegrateData merges the batches, and
  # merge.SCTAssay recomputes SCT residuals for the union of SCT features from each batch's counts:
  # genes missing from 521/522 -> "subscript out of bounds" at every k.weight (traceback, job
  # 16164893). The integration only uses the gene assay, so drop the other assays; keep the shared
  # genes; prefix cells with their sample when names collide (s9_cell keeps the original barcode).
  seus <- purrr::map(seus, function(s) {
    Seurat::DefaultAssay(s) <- "gene"   # the default assay cannot be removed
    for (a in setdiff(SeuratObject::Assays(s), "gene")) s[[a]] <- NULL
    s
  })
  shared <- Reduce(intersect, purrr::map(seus, rownames))
  if (any(purrr::map_int(seus, nrow) != length(shared))) {
    message("  keeping the ", length(shared), " genes shared by all batches")
    seus <- purrr::map(seus, function(s) s[shared, ])
  }
  if (anyDuplicated(unlist(purrr::map(seus, colnames)))) {
    message("  cell names repeat across batches; prefixing them with the sample")
    seus <- purrr::imap(seus, function(s, nm) SeuratObject::RenameCells(s, new.names = paste0(nm, "_", s$s9_cell)))
  }

  st <- .S9_INTEGRATION_SETTINGS[[gid]] %||% list()
  st <- list(reduction = st$reduction %||% "cca", dims = as.integer(st$dims %||% 30L))
  if (st$reduction != "cca" || st$dims != 30L) message(gid, ": integration with ", st$reduction, " anchors, ", st$dims, " dims")
  seu <- .s9_integrate_cca(seus, reduction = st$reduction, dims = st$dims)
  seu@misc$s9_integration <- st
  rm(seus); gc()
  seu <- Seurat::ScaleData(seu)
  seu <- seuratTools::seurat_reduce_dimensions(seu)
  if (st$dims == 30L) {
    seu <- seuratTools::seurat_cluster(seu, resolution = seq(0.2, 2.0, by = 0.2), seurat_assay = "integrated")
  } else {
    # seurat_cluster() and the UMAP in seurat_reduce_dimensions() use dims 1:30; redo both at st$dims
    seu <- Seurat::RunUMAP(seu, reduction = "pca", dims = 1:st$dims, verbose = FALSE)
    seu <- Seurat::FindNeighbors(seu, reduction = "pca", dims = 1:st$dims, verbose = FALSE)
    for (r in seq(0.2, 2.0, by = 0.2)) seu <- Seurat::FindClusters(seu, resolution = r, verbose = FALSE)
  }

  # v5 assays come out of integration split one layer per batch; a v3 Assay (e.g.
  # page_2p_vs_diploid's inputs) has no layers to join
  if (inherits(seu[["gene"]], "Assay5")) seu[["gene"]] <- SeuratObject::JoinLayers(seu[["gene"]])
  default_assay <- Seurat::DefaultAssay(seu)
  Seurat::DefaultAssay(seu) <- "gene"
  seu <- Seurat::CellCycleScoring(seu, s.features = Seurat::cc.genes.updated.2019$s.genes,
                                  g2m.features = Seurat::cc.genes.updated.2019$g2m.genes)
  Seurat::DefaultAssay(seu) <- default_assay
  if (!resolution %in% colnames(seu@meta.data)) stop(gid, ": no ", resolution, " after clustering")
  seu <- assign_auto_phase_clusters(seu, resolution, seurat_assay = "gene")
  seu$s9_group <- factor(seu$s9_group, levels = c("without", "with"))
  seu$s9_integration <- gid
  seu@misc$s9_dropped_tumors <- dropped

  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  path <- file.path(out_dir, paste0(gid, "_filtered_seu.rds"))
  saveRDS(seu, path)
  path
}

# Paired pseudobulk DESeq2 (~ tumor + group) on the cells of `seu`, tumors given
.s9_pseudobulk <- function(seu, tumors, min_count = 10) {
  seu <- seu[, which(seu$s9_tumor %in% tumors)]
  cnt <- SeuratObject::LayerData(seu, assay = "gene", layer = "counts")
  sample_of <- paste(seu$s9_tumor, seu$s9_group, sep = "|")
  mm <- Matrix::sparse.model.matrix(~ 0 + f, data.frame(f = factor(sample_of)))
  colnames(mm) <- sub("^f", "", colnames(mm))
  pb <- as.matrix(cnt %*% mm)
  pb <- round(pb[rowSums(pb) >= min_count, , drop = FALSE])
  cd <- data.frame(row.names = colnames(pb),
                   tumor = factor(sub("\\|.*", "", colnames(pb))),
                   group = factor(sub(".*\\|", "", colnames(pb)), levels = c("without", "with")))
  dds <- DESeq2::DESeqDataSetFromMatrix(pb, cd, design = ~ tumor + group)
  dds <- DESeq2::DESeq(dds, quiet = TRUE)
  DESeq2::results(dds, name = "group_with_vs_without") |>
    as.data.frame() |>
    tibble::rownames_to_column("symbol") |>
    tibble::as_tibble()
}

#' With-vs-without diffex inside each cluster of an S9 integration
#'
#' (a) per tumor: Wilcoxon in each (cluster, tumor) with at least `min_cells` per clone;
#'     gene locations from that tumor's own differing segments.
#' (b) pseudobulk: per cluster with at least `min_tumors` qualifying tumors, gene counts
#'     summed per tumor x clone, DESeq2 ~ tumor + group (Wald, with vs without). Also
#'     cluster "all" (every cell). n_tumors_cis = tumors in which the gene is cis.
#' (c) pooled (issue #63): Wilcoxon on all of a cluster's cells (and "all"), the integration taken as one
#'     sample, in clusters with >= `min_cells` per clone over all tumors.
#' Also writes the cell table (UMAP, clusters, group, tumor) for the plots.
#'
#' @param seu_path Output of integrate_s9_group()
#' @param group_tbl Rows of make_s9_integration_groups() for that group
#' @param min_cells,min_tumors Thresholds
#' @param out_dir Output directory
#' @param resolution NULL (default: the clusters stored by integrate_s9_group(), integrated_snn_res.0.4) or
#'   another integrated_snn_res.<r>; clusters are then re-assigned and phase-labelled at that resolution
#' @param patient_map CSV (sample, patient): samples of one patient are one tumor (issue #63); see s9_patient_of()
#' @return Paths: per_tumor, pseudobulk, counts, cells and pooled files
#' @export
s9_integrated_cluster_diffex <- function(seu_path, group_tbl, min_cells = 20, min_tumors = 2,
                                         out_dir = "results/fig_s9_t1e5/integrated", resolution = NULL,
                                         patient_map = "data/same_patient.csv") {
  gid <- unique(group_tbl$group_id)
  stopifnot(length(gid) == 1)
  dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
  seu <- readRDS(seu_path)
  Seurat::DefaultAssay(seu) <- "gene"
  seu$s9_group <- as.character(seu$s9_group)
  # integrate_s9_group() labels cells by sample (one integration batch per capture); samples of one
  # patient (patient_map, issue #63) become one tumor here, so their cells are tested and summed together
  if (!"s9_sample" %in% colnames(seu@meta.data)) seu$s9_sample <- as.character(seu$s9_tumor)
  group_tbl <- group_tbl[group_tbl$sample %in% unique(seu$s9_sample), ]   # tumors left out by integrate_s9_group()
  tumor_of <- c(.s9_tumor_labels(group_tbl$sample, patient_map), composite_diploid = "composite_diploid")
  seu$s9_tumor <- unname(tumor_of[seu$s9_sample])
  group_tbl$tumor <- unname(tumor_of[group_tbl$sample])
  # tumors with no within-tumor reference (endpoint route d, issue #64): their reference is every
  # "without" cell of the other samples (their diploid clones, or the composite diploid batch)
  no_ref <- unique(group_tbl$tumor[is.na(group_tbl$clone_without)])
  ref_cells <- function(tu) colnames(seu)[seu$s9_group == "without" & seu$s9_tumor != tu]
  if (dplyr::n_distinct(group_tbl$tumor) < min_tumors)
    message(gid, ": only ", dplyr::n_distinct(group_tbl$tumor), " patient(s); pseudobulk needs ", min_tumors)
  if (!is.null(resolution)) {
    if (!resolution %in% colnames(seu@meta.data)) seu <- .s9_add_resolution(seu, resolution)
    seu <- assign_auto_phase_clusters(seu, resolution, seurat_assay = "gene")
  }
  # every cell must be the with or the without clone of its tumor's pair (issue #61)
  for (i in seq_len(nrow(group_tbl))) {
    r <- group_tbl[i, ]
    k <- which(seu$s9_sample == r$sample)
    got <- s9_cell_groups(seu$s9_cell[k], r$clone_post, r$clone_with, r$clone_without)
    if (anyNA(got) || any(got != seu$s9_group[k]))
      stop(gid, " ", r$sample, ": ", sum(is.na(got) | got != seu$s9_group[k]),
           " cells are not the pair's with / without clone")
  }
  md <- seu@meta.data

  umap <- Seurat::Embeddings(seu, "umap")
  cells_path <- file.path(out_dir, paste0(gid, "_cells.csv.gz"))
  tibble::tibble(cell = colnames(seu), UMAP_1 = umap[, 1], UMAP_2 = umap[, 2],
                 clusters = as.character(md$clusters), phase_level = as.character(md$phase_level),
                 Phase = md$Phase, s9_group = md$s9_group, s9_tumor = md$s9_tumor, s9_sample = md$s9_sample, s9_key = md$s9_key,
                 group_id = gid, S.Score = md$S.Score, G2M.Score = md$G2M.Score,
                 resolution = if (is.null(resolution)) "integrated_snn_res.0.4" else resolution) |>
    dplyr::bind_cols(md[, grepl("^integrated_snn_res\\.", colnames(md)), drop = FALSE] |>
                       dplyr::mutate(dplyr::across(dplyr::everything(), as.character))) |>
    readr::write_csv(cells_path)

  # per tumor: the union of its samples' differing segments (a gene is cis if cis in any of them)
  loc <- purrr::map(split(seq_len(nrow(group_tbl)), group_tbl$tumor), function(ii) {
    list(segs = purrr::map_dfr(ii, function(i) {
           r <- group_tbl[i, ]
           s9_differing_segments(r$clone_post, r$joint_post, r$clone_with, r$clone_without)
         }),
         acq = unique(unlist(stringr::str_split(group_tbl$acquired[ii], ";"))))
  })

  counts <- .s9_counts(md, c("clusters", "phase_level", "s9_tumor"), min_cells) |>
    dplyr::filter(s9_tumor != "composite_diploid") |>
    dplyr::mutate(group_id = gid, error = NA_character_, reference = "own")
  for (tu in no_ref) {
    rc <- md[ref_cells(tu), , drop = FALSE]
    nref <- dplyr::count(rc, clusters, phase_level, name = "n_ref") |>
      dplyr::mutate(clusters = as.character(clusters), phase_level = as.character(phase_level))
    k <- counts$s9_tumor == tu
    counts$cells_without[k] <- tidyr::replace_na(nref$n_ref[match(paste(counts$clusters[k], counts$phase_level[k]),
                                                                  paste(nref$clusters, nref$phase_level))], 0L)
    counts$tested[k] <- counts$cells_with[k] >= min_cells & counts$cells_without[k] >= min_cells
    counts$reference[k] <- "pooled diploid of the other samples"
  }
  # cells of one tumor's test in a cluster: its own cells, plus the pooled reference for a no-ref tumor
  test_cells <- function(tu, cl) {
    in_cl <- if (identical(cl, "all")) rep(TRUE, ncol(seu)) else seu$clusters == cl
    colnames(seu)[in_cl & (seu$s9_tumor == tu | (tu %in% no_ref & colnames(seu) %in% ref_cells(tu)))]
  }

  # (a) per tumor
  per_tumor <- list()
  for (j in which(counts$tested)) {
    cl <- as.character(counts$clusters[j]); tu <- counts$s9_tumor[j]
    res <- tryCatch(.s9_wilcox(seu[, test_cells(tu, cl)]), error = function(e) conditionMessage(e))
    if (is.character(res)) { counts$error[j] <- res; message(cl, " ", tu, ": ", res); next }
    per_tumor[[length(per_tumor) + 1]] <- res |>
      dplyr::left_join(s9_locate_genes(res$symbol, loc[[tu]]$segs, loc[[tu]]$acq), by = "symbol") |>
      dplyr::mutate(clusters = cl, phase_level = as.character(counts$phase_level[j]), s9_tumor = tu,
                    cells_with = counts$cells_with[j], cells_without = counts$cells_without[j])
  }
  per_tumor <- dplyr::bind_rows(per_tumor) |> dplyr::mutate(group_id = gid)

  # (b) pseudobulk
  # pseudobulk pairs clones within a tumor (~ tumor + group): no-ref tumors add nothing and are left out
  cis_by_tumor <- purrr::imap_dfr(loc, function(l, tu) {
    s9_locate_genes(rownames(seu), l$segs, l$acq) |> dplyr::transmute(symbol, s9_tumor = tu, location)
  })
  n_cis <- cis_by_tumor |>
    dplyr::group_by(symbol) |>
    dplyr::summarise(n_tumors_cis = sum(location == "cis"), .groups = "drop")
  pb_sets <- counts |>
    dplyr::filter(tested, reference == "own") |>
    dplyr::group_by(clusters, phase_level) |>
    dplyr::summarise(tumors = list(s9_tumor), .groups = "drop") |>
    dplyr::filter(lengths(tumors) >= min_tumors) |>
    dplyr::mutate(clusters = as.character(clusters), phase_level = as.character(phase_level))
  all_ok <- counts |>
    dplyr::filter(reference == "own") |>
    dplyr::group_by(s9_tumor) |>
    dplyr::summarise(ok = sum(cells_with) >= min_cells & sum(cells_without) >= min_cells) |>
    dplyr::filter(ok) |>
    dplyr::pull(s9_tumor)
  if (length(all_ok) >= min_tumors)
    pb_sets <- dplyr::bind_rows(tibble::tibble(clusters = "all", phase_level = "all", tumors = list(all_ok)), pb_sets)
  pseudobulk <- purrr::pmap_dfr(pb_sets, function(clusters, phase_level, tumors) {
    cells <- if (clusters == "all") colnames(seu) else colnames(seu)[seu$clusters == clusters]
    res <- tryCatch(.s9_pseudobulk(seu[, cells], tumors), error = function(e) conditionMessage(e))
    if (is.character(res)) { message("pseudobulk ", clusters, ": ", res); return(NULL) }
    res |> dplyr::mutate(clusters = clusters, phase_level = phase_level, n_tumors = length(tumors),
                         tumors = paste(tumors, collapse = ";"))
  })
  if (nrow(pseudobulk) > 0)
    pseudobulk <- pseudobulk |>
      dplyr::left_join(n_cis, by = "symbol") |>
      dplyr::left_join(dplyr::distinct(annotables::grch38, symbol, .keep_all = TRUE) |>
                         dplyr::select(symbol, chr), by = "symbol") |>
      dplyr::mutate(group_id = gid)

  # (c) pooled (issue #63): Wilcoxon on all of a cluster's cells, the integration taken as one sample
  # (no tumor term); clusters with >= min_cells per clone over all tumors, plus "all"
  pooled_n <- md |>
    dplyr::filter(!is.na(s9_group)) |>
    dplyr::count(clusters, phase_level, s9_group) |>
    tidyr::pivot_wider(names_from = s9_group, values_from = n, values_fill = 0) |>
    dplyr::mutate(clusters = as.character(clusters), phase_level = as.character(phase_level))
  pooled_sets <- dplyr::bind_rows(
    tibble::tibble(clusters = "all", phase_level = "all",
                   with = sum(md$s9_group == "with", na.rm = TRUE),
                   without = sum(md$s9_group == "without", na.rm = TRUE)),
    dplyr::filter(pooled_n, with >= min_cells, without >= min_cells))
  pooled <- purrr::pmap_dfr(pooled_sets, function(clusters, phase_level, with, without) {
    cells <- if (clusters == "all") colnames(seu) else colnames(seu)[seu$clusters == clusters]
    res <- tryCatch(.s9_wilcox(seu[, cells]), error = function(e) conditionMessage(e))
    if (is.character(res)) { message("pooled ", clusters, ": ", res); return(NULL) }
    res |> dplyr::mutate(clusters = clusters, phase_level = phase_level, cells_with = with, cells_without = without)
  })
  if (nrow(pooled) > 0)
    pooled <- pooled |>
      dplyr::left_join(n_cis, by = "symbol") |>
      dplyr::left_join(dplyr::distinct(annotables::grch38, symbol, .keep_all = TRUE) |>
                         dplyr::select(symbol, chr), by = "symbol") |>
      dplyr::mutate(group_id = gid)

  paths <- c(per_tumor = file.path(out_dir, paste0(gid, "_per_tumor.csv")),
             pseudobulk = file.path(out_dir, paste0(gid, "_pseudobulk.csv")),
             counts = file.path(out_dir, paste0(gid, "_counts.csv")),
             cells = cells_path,
             pooled = file.path(out_dir, paste0(gid, "_pooled.csv")))
  readr::write_csv(per_tumor, paths[["per_tumor"]])
  readr::write_csv(pseudobulk, paths[["pseudobulk"]])
  readr::write_csv(pooled, paths[["pooled"]])
  readr::write_csv(counts, paths[["counts"]])
  unname(paths)
}

# ---- plots -------------------------------------------------------------------

.S9_P_ADJ_MAX <- 0.1
.S9_OWN_GENES <- 4   # per comparison / tumor in the "own top genes" panels (half up, half down)
.S9_MIN_LOG2FC <- 0   # no fold-change cutoff (issue #61): significant = p adj <= .S9_P_ADJ_MAX

# Genes significant in the most columns, then by mean |FC|; half up, half down if split
.s9_pick_genes <- function(d, n, split_sign, fc = "avg_log2FC", p = "p_val_adj") {
  sig <- d[!is.na(d[[p]]) & d[[p]] <= .S9_P_ADJ_MAX & abs(d[[fc]]) >= .S9_MIN_LOG2FC, ]
  if (nrow(sig) == 0) return(character())
  ranked <- sig |>
    dplyr::group_by(symbol) |>
    dplyr::summarise(rec = dplyr::n_distinct(column), m = mean(.data[[fc]]), .groups = "drop") |>
    dplyr::arrange(dplyr::desc(rec), dplyr::desc(abs(m)))
  if (!split_sign) return(utils::head(ranked$symbol, n))
  c(utils::head(ranked$symbol[ranked$m > 0], n / 2), utils::head(ranked$symbol[ranked$m < 0], n / 2))
}

# One categorical palette for the integrated clusters on every panel (issue #71). Kelly's
# maximum-contrast colours (white and black left out), reordered so neighbouring levels differ in hue;
# ggplot2's default hue scale gave adjacent clusters adjacent hues. More than 20 levels: hue fill-in.
.S9_CLUSTER_COLS <- c("#BE0032", "#0067A5", "#F38400", "#008856", "#875692", "#F3C300", "#A1CAF1",
                      "#882D17", "#E68FAC", "#848482", "#8DB600", "#604E97", "#F99379", "#2B3D26",
                      "#DCD300", "#B3446C", "#C2B280", "#654522", "#E25822", "#F6A600")
.s9_cluster_palette <- function(lev) {
  cols <- if (length(lev) <= length(.S9_CLUSTER_COLS)) .S9_CLUSTER_COLS[seq_along(lev)] else
    c(.S9_CLUSTER_COLS, scales::hue_pal()(length(lev) - length(.S9_CLUSTER_COLS)))
  stats::setNames(cols, lev)
}

# Cell-cycle centroids (mean S / G2M score) per clone x cluster (issue #63). `ok` = the cluster has
# >= min_cells cells in both clones; `wide` holds those clusters only, one row with both centroids.
.s9_cc_centroids <- function(ce, lev, min_cells = 20) {
  long <- ce |>
    dplyr::filter(!is.na(s9_group), !is.na(S.Score), !is.na(G2M.Score)) |>
    dplyr::group_by(s9_group, clusters) |>
    dplyr::summarise(S.Score = mean(S.Score), G2M.Score = mean(G2M.Score), n = dplyr::n(), .groups = "drop") |>
    # share of that clone's cells in the cluster (issue #71: centroid size = proportion, not cell count)
    dplyr::group_by(s9_group) |> dplyr::mutate(prop = n / sum(n)) |>
    dplyr::group_by(clusters) |>
    dplyr::mutate(ok = dplyr::n() == 2 & all(n >= min_cells)) |>
    dplyr::ungroup() |>
    dplyr::mutate(clusters = factor(clusters, levels = lev), s9_group = factor(s9_group, c("without", "with")))
  wide <- long |>
    dplyr::filter(ok) |>
    dplyr::select(clusters, s9_group, S.Score, G2M.Score, n, prop) |>
    tidyr::pivot_wider(names_from = s9_group, values_from = c(S.Score, G2M.Score, n, prop), names_sep = "_") |>
    dplyr::rename(S_without = S.Score_without, S_with = S.Score_with,
                  G2M_without = G2M.Score_without, G2M_with = G2M.Score_with)
  list(long = long, wide = wide)
}

# Pooled Wilcoxon vs pseudobulk in each cluster tested by both (issue #63): significant genes
# (p adj <= .S9_P_ADJ_MAX) in both / pooled only / pseudobulk only, and Spearman rho of log2FC
.s9_pooled_vs_pseudobulk <- function(po, pb) {
  if (nrow(po) == 0 || nrow(pb) == 0) return(NULL)
  j <- dplyr::inner_join(
    dplyr::transmute(po, group_id, clusters, symbol, fc_po = avg_log2FC, sig_po = !is.na(p_val_adj) & p_val_adj <= .S9_P_ADJ_MAX),
    dplyr::transmute(pb, group_id, clusters, symbol, fc_pb = log2FoldChange, sig_pb = !is.na(padj) & padj <= .S9_P_ADJ_MAX),
    by = c("group_id", "clusters", "symbol"))
  j |>
    dplyr::group_by(group_id, clusters) |>
    dplyr::summarise(genes_tested_both = dplyr::n(),
                     sig_both = sum(sig_po & sig_pb), sig_pooled_only = sum(sig_po & !sig_pb),
                     sig_pseudobulk_only = sum(!sig_po & sig_pb),
                     rho_log2fc = suppressWarnings(stats::cor(fc_po, fc_pb, method = "spearman", use = "complete.obs")),
                     .groups = "drop")
}

# Union over units (comparisons or tumors) of each unit's own top genes, so every unit is represented
.s9_own_genes <- function(d, unit, n = .S9_OWN_GENES, ...) {
  unique(unlist(lapply(split(d, d[[unit]]), .s9_pick_genes, n = n, split_sign = TRUE, ...)))
}

.s9_bubble <- function(d, genes, title, fc = "avg_log2FC", p = "p_val_adj", fc_cap = 3, nlp_cap = 50) {
  if (length(genes) == 0)
    return(ggplot() + theme_void() + labs(title = title, subtitle = "no significant genes"))
  d <- d[d$symbol %in% genes, ]
  ord <- d |> dplyr::group_by(symbol) |> dplyr::summarise(m = mean(.data[[fc]])) |> dplyr::arrange(m) |> dplyr::pull(symbol)
  # only significant values are drawn (issue #71: no non-significant triangles in the final figures);
  # every value stays in the xlsx. Factor levels keep every gene row and column.
  d |>
    dplyr::mutate(symbol = factor(symbol, levels = ord),
                  sig = !is.na(.data[[p]]) & .data[[p]] <= .S9_P_ADJ_MAX & abs(.data[[fc]]) >= .S9_MIN_LOG2FC,
                  nlp = pmin(-log10(.data[[p]]), nlp_cap), lfc = .data[[fc]]) |>
    dplyr::filter(sig) |>
    ggplot(aes(x = column, y = symbol)) +
    geom_point(aes(size = nlp, fill = lfc), shape = 21, stroke = 0.3) +
    scale_fill_gradient2(low = "#2166AC", mid = "white", high = "#B2182B", name = "log2FC",
                         limits = c(-fc_cap, fc_cap), oob = scales::squish) +
    scale_y_discrete(drop = FALSE) +
    scale_size_area(max_size = 4, limits = c(0, nlp_cap), breaks = c(1, 5, 10, 25, 50),
                    name = "-log10 p adj\n(capped at 50)") +
    scale_x_discrete(drop = FALSE) +
    labs(title = title, x = NULL, y = NULL) +
    theme_minimal(base_size = 8) +
    theme(axis.text.x = element_text(angle = 60, hjust = 1), panel.grid.major = element_line(linewidth = 0.2))
}

.s9_save_pages <- function(plots, sizes, out_prefix) {
  dir.create(dirname(out_prefix), recursive = TRUE, showWarnings = FALSE)
  pdfs <- character()
  for (nm in names(plots)) {
    if (inherits(plots[[nm]], "patchwork"))   # bold panel letters on every subplot (#53)
      plots[[nm]] <- plots[[nm]] & theme(plot.tag = element_text(size = 12, face = "bold"))
    ggsave(sprintf("%s_%s.png", out_prefix, nm), plots[[nm]], width = sizes[[nm]][1],
           height = sizes[[nm]][2], dpi = 150, bg = "white", limitsize = FALSE)
    pdfs[nm] <- tempfile(tmpdir = Sys.getenv("TMPDIR", tempdir()), fileext = ".pdf")
    ggsave(pdfs[nm], plots[[nm]], width = sizes[[nm]][1], height = sizes[[nm]][2],
           device = grDevices::cairo_pdf, limitsize = FALSE)
  }
  qpdf::pdf_combine(pdfs, paste0(out_prefix, ".pdf"))
  unlink(pdfs)
  c(paste0(out_prefix, ".pdf"), sprintf("%s_%s.png", out_prefix, names(plots)))
}

# Clone distribution within each cluster vs the tumor as a whole (issue #52).
# `d`: one row per unit x cluster with n_with / n_without cells. Per cluster, a 2x2 Fisher test of
# (with, without) x (this cluster, rest of the unit); BH within each unit. log2_or > 0 = the clone
# with the SCNA is enriched in the cluster (0.5 added to every cell of the table for the estimate).
.S9_COMP_P_ADJ_MAX <- 0.05
.s9_composition_test <- function(d, unit_cols) {
  d |>
    dplyr::group_by(dplyr::across(dplyr::all_of(unit_cols))) |>
    dplyr::mutate(rest_with = sum(n_with) - n_with, rest_without = sum(n_without) - n_without) |>
    dplyr::ungroup() |>
    dplyr::mutate(
      p = purrr::pmap_dbl(list(n_with, n_without, rest_with, rest_without), function(a, b, c, d)
        stats::fisher.test(matrix(c(a, c, b, d), 2))$p.value),
      log2_or = log2(((n_with + 0.5) * (rest_without + 0.5)) / ((n_without + 0.5) * (rest_with + 0.5))),
      frac_with_cluster = n_with / (n_with + n_without),
      frac_with_unit = (n_with + rest_with) / (n_with + rest_with + n_without + rest_without)) |>
    dplyr::group_by(dplyr::across(dplyr::all_of(unit_cols))) |>
    dplyr::mutate(padj = stats::p.adjust(p, "BH")) |>
    dplyr::ungroup() |>
    dplyr::mutate(sig = factor(padj <= .S9_COMP_P_ADJ_MAX, c(TRUE, FALSE), c("yes", "no")))
}

# Bubble grid: x = cluster, y = unit (tumor or pair). Fill = log2 odds ratio (red = the clone with the
# SCNA enriched in the cluster, blue = depleted); size = -log10 Fisher p adj; black outline = p adj <=
# 0.05. Encoding swapped on 2026-12-11 (issue #64) to match the gene bubbles (fill = effect, size = p).
.S9_COMP_LOR_CAP <- 4
.S9_COMP_NLP_CAP <- 10
.s9_composition_plot <- function(ct, y, title) {
  if (nrow(ct) == 0) return(ggplot() + theme_void() + labs(title = title, subtitle = "no clusters"))
  # cells per unit in the y labels
  n_unit <- tapply(ct$n_with + ct$n_without, as.character(ct[[y]]), sum)
  ct[[y]] <- factor(ct[[y]])
  lv <- levels(ct[[y]])
  ct[[y]] <- factor(sprintf("%s (n=%d)", ct[[y]], n_unit[as.character(ct[[y]])]),
                    levels = sprintf("%s (n=%d)", lv, n_unit[lv]))
  ct <- ct |> dplyr::mutate(lor = pmax(pmin(log2_or, .S9_COMP_LOR_CAP), -.S9_COMP_LOR_CAP),
                            nlp = pmin(-log10(padj), .S9_COMP_NLP_CAP),
                            outline = ifelse(sig == "yes", "black", "grey70"))
  ggplot(ct, aes(x = clusters, y = .data[[y]])) +
    geom_point(aes(size = nlp, fill = lor, colour = outline), shape = 21, stroke = 0.4) +
    scale_colour_identity() +
    scale_fill_gradient2(low = "#2166AC", mid = "white", high = "#B2182B",
                         limits = c(-.S9_COMP_LOR_CAP, .S9_COMP_LOR_CAP), oob = scales::squish,
                         breaks = c(-4, -2, 0, 2, 4),
                         name = "log2 odds ratio\n(+ = enriched\nwith SCNA;\ncapped at 4)") +
    scale_size_area(max_size = 4, limits = c(0, .S9_COMP_NLP_CAP), breaks = c(1.3, 2, 5, 10),
                    name = "-log10 Fisher p adj\n(capped at 10;\n1.3 = 0.05; black\noutline = p adj <= 0.05)") +
    scale_x_discrete(drop = FALSE) +
    labs(title = title, x = NULL, y = NULL) +
    theme_minimal(base_size = 8) +
    theme(axis.text.x = element_text(angle = 60, hjust = 1), panel.grid.major = element_line(linewidth = 0.2),
          legend.box = "horizontal", legend.key.height = grid::unit(0.35, "cm"))
}

# Short tumor labels for the integration pages (issue #64): the last 3 digits of each sample
# ("SRX10264517+SRX10264518" -> "517+518"), full IDs if that would make two tumors collide
.s9_short_tumor <- function(x) {
  x <- as.character(x)
  sh <- ifelse(x == "composite_diploid", "composite",
               stringr::str_replace_all(x, "SR[RX][0-9]*([0-9]{3})", "\\1"))
  if (anyDuplicated(unique(data.frame(x, sh))$sh)) x else sh
}

# Read and bind CSVs, skipping zero-row tables (they come back all-character)
.s9_read_many <- function(paths, ...) {
  purrr::map(paths, readr::read_csv, show_col_types = FALSE, ...) |>
    purrr::keep(~ nrow(.x) > 0) |>
    dplyr::bind_rows()
}

#' Bubble pages and tables for the per-tumor within-cluster S9 diffex
#'
#' One page per S9 page; columns = pair x cluster; cis and outside-cis panels.
#' @param diffex_paths Output of s9_within_cluster_diffex() (all branches)
#' @param pairs Output of read_s9_pairs()
#' @param out_prefix PDF/PNG prefix
#' @param xlsx Summary workbook
#' @param n_genes Genes shown per comparison.
#' @return Paths written
#' @export
plot_s9_cluster_diffex <- function(diffex_paths, pairs,
                                   out_prefix = "doc/external_figures_and_tables/Fig_S9_cluster_diffex_t1e5",
                                   xlsx = "results/fig_s9_t1e5/cluster_diffex/fig_s9_cluster_diffex.xlsx",
                                   n_genes = 40) {
  diffex_paths <- unlist(diffex_paths)
  de <- .s9_read_many(stringr::str_subset(diffex_paths, "_counts\\.csv$", negate = TRUE),
                       col_types = readr::cols(chr = "c", edge_other = "c", cis_segments = "c", clusters = "c"))
  counts <- .s9_read_many(stringr::str_subset(diffex_paths, "_counts\\.csv$"),
                           col_types = readr::cols(clusters = "c", error = "c"))
  if (nrow(de) == 0) stop("no cluster was tested in any S9 pair")
  de <- de |> dplyr::mutate(column = sprintf("%s it%d %s\n%s", sample, iteration, pair, clusters))
  # clone distribution in each cluster vs the whole tumor, over every cluster (tested or not)
  comp <- counts |>
    dplyr::transmute(key, sample, page, clusters, phase_level, n_with = cells_with, n_without = cells_without) |>
    .s9_composition_test("key") |>
    dplyr::mutate(unit = stringr::str_replace(key, paste0("^(", .S9_SAMPLE_RE, ")_it([0-9]+)_"), "\\1 it\\2 "))
  plots <- list(); sizes <- list()
  for (pg in unique(pairs$page)) {
    d <- dplyr::filter(de, page == pg)
    if (nrow(d) == 0) { message("page skipped (nothing tested): ", pg); next }
    lev <- d |> dplyr::distinct(column, sample, iteration, pair, phase_level, clusters) |>
      dplyr::arrange(sample, iteration, pair, phase_level, clusters) |> dplyr::pull(column)
    d$column <- factor(d$column, levels = unique(lev))
    gain <- !all(stringr::str_detect(stringr::str_split(d$acquired[1], ";")[[1]], "-$"))
    cis <- dplyr::filter(d, location == "cis"); trans <- dplyr::filter(d, !location %in% c("cis", "unmapped"))
    g_cis <- .s9_pick_genes(cis, n_genes, split_sign = !gain)
    g_trans <- .s9_pick_genes(trans, n_genes, split_sign = TRUE)
    nm <- s9_slug(pg)
    cp <- dplyr::filter(comp, page == pg)
    # cluster names are local to each tumor (issue #61): prefix them with the tumor
    cp <- dplyr::mutate(cp, clusters = paste0(substr(sample, nchar(sample) - 2, nchar(sample)), ":", clusters))
    cp$clusters <- factor(cp$clusters, levels = unique(cp$clusters[order(cp$sample, cp$phase_level, cp$clusters)]))
    cp$unit <- factor(cp$unit, levels = rev(sort(unique(cp$unit))))
    comp_plot <- .s9_composition_plot(cp, "unit",
      "clone distribution in each per-tumor cluster (not integrated; tumor:cluster) vs the whole tumor")
    n_units <- nlevels(cp$unit)
    mapped <- dplyr::filter(d, location != "unmapped")
    g_focus <- .s9_own_genes(mapped, "key")
    focus <- .s9_bubble(mapped, g_focus, paste0("each comparison's own top genes (", .S9_OWN_GENES / 2, " up, ",
                                                .S9_OWN_GENES / 2, " down per comparison), cis or trans"))
    plots[[nm]] <- ((.s9_bubble(cis, g_cis, "cis (in the acquired RB SCNA segments)") |
                       .s9_bubble(trans, g_trans, "outside them")) / comp_plot / focus) +
      plot_layout(guides = "collect", heights = c(max(length(g_cis), length(g_trans), 8), n_units + 4,
                                                  max(length(g_focus), 3))) +
      plot_annotation(
        title = paste("Fig. S9 within-cluster clone diffex:", pg),
        tag_levels = "A",
        caption = stringr::str_wrap(paste0(
          "Clone with the SCNA vs its comparison clone inside each cluster (", d$resolution[1],
          ", phase-labelled) with >= 20 cells per clone; Wilcoxon, assay gene. Columns = pair x cluster. ",
          "(A) Genes in the acquired RB SCNA segments (cis) and (B) genes outside them. Gene selection: genes significant ",
          "(p adj <= 0.1; no fold-change cutoff) in >= 1 column, ranked by the number of columns where significant, then by mean |log2FC|; ",
          "the top ", n_genes, if (gain) " in A" else "", if (gain) paste0(" and the top ", n_genes / 2, " up and ", n_genes / 2,
          " down in B" ) else paste0(" (", n_genes / 2, " up and ", n_genes / 2, " down) in A and B"), ". ",
          "Rows are ordered by mean log2FC across columns, highest at the top. Fill = log2FC (positive = higher with the SCNA), ",
          "size = -log10 p adj; only significant values are shown (p adj <= 0.1). ",
          "(C) Per cluster, Fisher test of clone (with / without) x (this cluster / rest of the tumor's S9 pair cells), ",
          "BH within the pair; fill = log2 odds ratio (red = the clone with the SCNA over-represented), size = -log10 p adj, ",
          "black outline = p adj <= 0.05. Cluster names are per tumor (tumor:cluster): the same name in two tumors is not the same cluster. ",
          "(D) Each comparison's own top genes: per pair, the ", .S9_OWN_GENES / 2, " up and ", .S9_OWN_GENES / 2,
          " down significant in the most of its clusters (then mean |log2FC|), cis or trans; shown in every column."), 160),
        theme = theme(plot.caption = element_text(hjust = 0)))
    sizes[[nm]] <- c(max(9, 2 * (3 + 0.28 * nlevels(d$column)), 2 * (3 + 0.2 * nlevels(cp$clusters))),
                     max(9, max(5, 2.8 + 0.12 * max(length(g_cis), length(g_trans))) + 0.12 * (n_units + 4) + 1.4) +
                       0.12 * max(length(g_focus), 3) + 0.8)
  }
  out <- .s9_save_pages(plots, sizes, out_prefix)
  sig <- de |> dplyr::filter(p_val_adj <= .S9_P_ADJ_MAX, abs(avg_log2FC) >= .S9_MIN_LOG2FC)
  summary <- counts |>
    dplyr::left_join(
      sig |> dplyr::filter(location != "unmapped") |> dplyr::mutate(where = ifelse(location == "cis", "cis", "trans"),
                           dir = ifelse(avg_log2FC > 0, "up", "down")) |>
        dplyr::count(key, clusters, where, dir) |>
        tidyr::pivot_wider(names_from = c(where, dir), values_from = n, names_prefix = "n_sig_", values_fill = 0),
      by = c("key", "clusters")) |>
    dplyr::mutate(dplyr::across(dplyr::starts_with("n_sig_"), ~ tidyr::replace_na(.x, 0)))
  writexl::write_xlsx(list(
    readme = tibble::tibble(note = c(
      "Fig. S9 within-cluster clone diffex (numbatHelpers s9_within_cluster_diffex; targets s9_cluster_diffex).",
      "Each S9 pair (clone with the SCNA vs its comparison clone, t=1e-5 clone_post at the panel's iteration) tested inside each cluster of the filtered object.",
      paste0("Clusters: ", paste(unique(de$resolution), collapse = ", "), ", phase-labelled by assign_auto_phase_clusters(). Tested when both clones have >= 20 cells there."),
      "Wilcoxon (FindMarkers, assay gene, logfc.threshold 0, min.pct 0.05). Significant: p adj <= 0.1 (no fold-change cutoff); positive = higher with the SCNA.",
      "Full tables: results/fig_s9_t1e5/cluster_diffex/<sample>_it<r>_<pair>.csv; cells per cluster: <key>_counts.csv.",
      "cluster_composition: per pair x cluster, Fisher test of clone (with/without) x (cluster/rest of the pair's cells); BH within pair; significant at p adj <= 0.05; log2_or with 0.5 added to each cell.")),
    clusters = summary,
    cluster_composition = comp,
    all_significant = sig |> dplyr::select(-column) |> dplyr::arrange(page, key, clusters, location != "cis", p_val_adj)),
    xlsx)
  c(out, xlsx)
}

#' Pages and tables for the S9 clone-pair integrations
#'
#' One page per group: UMAPs (cluster, clone, tumor), per-tumor cluster composition by
#' clone, pseudobulk cis / outside-cis bubbles by cluster, and per-tumor recurrence.
#' @param diffex_paths Output of s9_integrated_cluster_diffex() (all branches)
#' @param groups Output of make_s9_integration_groups()
#' @param out_prefix PDF/PNG prefix
#' @param xlsx Summary workbook
#' @param n_genes Genes shown per comparison.
#' @param complexity_csv Per-pair non-RB SCNA table from make_s9_integration_groups() (issue #64);
#'   focal non-RB co-acquisitions of the members are listed in the page subtitle. Missing = skipped.
#' @return Paths written
#' @export
plot_s9_integrations <- function(diffex_paths, groups,
                                 out_prefix = "doc/external_figures_and_tables/Fig_S9_integrations_t1e5",
                                 xlsx = "results/fig_s9_t1e5/integrated/fig_s9_integrations.xlsx",
                                 n_genes = 40,
                                 complexity_csv = "results/fig_s9_t1e5/integrated/pair_complexity.csv") {
  cx <- if (!is.null(complexity_csv) && file.exists(complexity_csv))
    readr::read_csv(complexity_csv, show_col_types = FALSE, col_types = readr::cols(.default = "c")) else NULL
  diffex_paths <- unlist(diffex_paths)
  rd <- function(suffix, ...) .s9_read_many(stringr::str_subset(diffex_paths, paste0(suffix, "$")), ...)
  pt <- rd("_per_tumor\\.csv", col_types = readr::cols(chr = "c", clusters = "c"))
  pb <- rd("_pseudobulk\\.csv", col_types = readr::cols(chr = "c", clusters = "c"))
  ct <- rd("_counts\\.csv", col_types = readr::cols(clusters = "c", error = "c"))
  cells <- rd("_cells\\.csv\\.gz", col_types = readr::cols(clusters = "c"))
  if (nrow(pt) == 0) pt <- tibble::tibble(group_id = character(), symbol = character(), clusters = character(),
                                          location = character(), s9_tumor = character(),
                                          avg_log2FC = double(), p_val_adj = double())
  if (nrow(pb) == 0) pb <- tibble::tibble(group_id = character(), symbol = character(), clusters = character(),
                                          n_tumors = integer(), n_tumors_cis = integer(),
                                          log2FoldChange = double(), padj = double())
  # pooled Wilcoxon (issue #63); older diffex runs have no _pooled.csv
  po <- rd("_pooled\\.csv", col_types = readr::cols(chr = "c", clusters = "c"))
  if (nrow(po) == 0) po <- tibble::tibble(group_id = character(), symbol = character(), clusters = character(),
                                          n_tumors_cis = integer(), chr = character(),
                                          avg_log2FC = double(), p_val_adj = double())
  plots <- list(); sizes <- list(); summ <- list(); comp_list <- list(); pvp <- list()
  for (gid in unique(groups$group_id)) {
    g <- dplyr::filter(groups, group_id == gid)
    ce <- cells[cells$group_id == gid, ]
    if (nrow(ce) == 0) { message("group skipped (no cells table): ", gid); next }
    lev <- ce |> dplyr::distinct(phase_level, clusters) |> dplyr::arrange(phase_level, clusters) |> dplyr::pull(clusters)
    lev <- unique(lev)
    # short tumor labels ("517+518"; endpoint groups add the route, "593 (c)") on every panel (issue #64)
    route_of <- stats::setNames(stringr::str_match(g$page, "route ([a-z])$")[, 2], g$sample)
    tum <- unique(ce[c("s9_tumor", "s9_sample")])
    short <- .s9_short_tumor(tum$s9_tumor)
    rt <- route_of[tum$s9_sample]
    tum$label <- ifelse(is.na(rt), short, sprintf("%s (%s)", short, rt))
    tmap <- tapply(tum$label, tum$s9_tumor, `[`, 1)
    no_ref <- unique(ce$s9_tumor[ce$s9_sample %in% g$sample[is.na(g$clone_without)]])
    ce$s9_tumor <- unname(tmap[ce$s9_tumor])
    no_ref <- unname(tmap[no_ref])
    # composition (D, E): a tumor with no within-tumor reference (route d) is compared with the pooled
    # diploid cells of the other samples (or the composite); the composite batch is not a tumor row
    ce_comp <- dplyr::bind_rows(
      dplyr::filter(ce, s9_tumor != "composite"),
      purrr::map_dfr(no_ref, function(tu) dplyr::mutate(dplyr::filter(ce, s9_group == "without", s9_tumor != tu), s9_tumor = tu)))
    # many clusters: two legend columns, smaller keys, so the legend fits the row (issue #67: s_7 and
    # s_star_11 were cut off in alone_1q)
    # legend keys opaque (issue #71: at the points' alpha they looked paler than the centroids)
    leg_guide <- function(n) guide_legend(ncol = if (n > 8) 2 else 1, override.aes = list(size = 2, alpha = 1))
    leg_theme <- theme(legend.key.size = grid::unit(0.25, "cm"), legend.text = element_text(size = 6))
    # one cluster palette on A, D and F (issue #71), indexed by `lev` so the colours agree across panels
    pal <- .s9_cluster_palette(lev)
    um <- function(col, title) {
      d <- ce[sample(nrow(ce)), ]
      if (col == "clusters") d$clusters <- factor(d$clusters, levels = lev)
      p <- ggplot(d, aes(UMAP_1, UMAP_2, color = .data[[col]])) +
        geom_point(size = 0.2, alpha = 0.6) + labs(title = title, color = NULL) +
        theme_void(base_size = 8) + guides(color = leg_guide(dplyr::n_distinct(ce[[col]]))) + leg_theme
      if (col == "clusters") p <- p + scale_color_manual(values = pal, drop = FALSE)
      p
    }
    # D: strips = short tumor label and cells (issue #64: the full IDs were cut off)
    n_tu <- dplyr::count(ce_comp, s9_tumor, s9_group) |>
      tidyr::pivot_wider(names_from = s9_group, values_from = n, values_fill = 0)
    strip <- stats::setNames(sprintf("%s\n%d / %d", n_tu$s9_tumor, n_tu$with, n_tu$without), n_tu$s9_tumor)
    comp <- ce_comp |>
      dplyr::count(s9_tumor, s9_group, clusters) |>
      dplyr::group_by(s9_tumor, s9_group) |> dplyr::mutate(frac = n / sum(n)) |> dplyr::ungroup() |>
      dplyr::mutate(clusters = factor(clusters, levels = lev),
                    s9_group = factor(s9_group, levels = c("without", "with"), labels = c("w/o", "with")),
                    s9_tumor = factor(strip[s9_tumor], levels = strip[sort(names(strip))])) |>
      ggplot(aes(x = s9_group, y = frac, fill = clusters)) + geom_col(width = 0.8) +
      scale_fill_manual(values = pal, drop = FALSE) +
      facet_wrap(~s9_tumor, nrow = 1) +
      labs(title = "cluster composition by clone (strip: tumor, cells with / without)", x = NULL, y = "fraction of cells", fill = NULL) +
      theme_minimal(base_size = 8) + theme(legend.position = "bottom", legend.key.size = grid::unit(0.3, "cm"),
                                           strip.text = element_text(size = 6.5)) +
      guides(fill = guide_legend(nrow = 1))
    pbg <- dplyr::filter(pb, group_id == gid) |>
      dplyr::mutate(column = factor(sprintf("%s (n=%d)", clusters, n_tumors),
                                    levels = unique(sprintf("%s (n=%d)", clusters, n_tumors)[order(clusters != "all", match(clusters, lev))])))
    # the pooled 'all' column is kept in the xlsx but not plotted: its p values dwarf the per-cluster ones (#53)
    pbp <- dplyr::filter(pbg, clusters != "all") |> dplyr::mutate(column = droplevels(column))
    pb_cis <- dplyr::filter(pbp, n_tumors_cis > 0); pb_trans <- dplyr::filter(pbp, n_tumors_cis == 0 | is.na(n_tumors_cis), !is.na(chr))
    gain <- !all(stringr::str_detect(stringr::str_split(g$acquired[1], ";")[[1]], "-$"))
    gc_ <- .s9_pick_genes(pb_cis, n_genes, !gain, fc = "log2FoldChange", p = "padj")
    gt_ <- .s9_pick_genes(pb_trans, n_genes, TRUE, fc = "log2FoldChange", p = "padj")
    # per-tumor Wilcoxon recurrence, cis and outside cis as separate plots (issue #52)
    rec <- dplyr::filter(pt, group_id == gid, p_val_adj <= .S9_P_ADJ_MAX, abs(avg_log2FC) >= .S9_MIN_LOG2FC,
                         location != "unmapped") |>
      dplyr::mutate(where = ifelse(location == "cis", "cis", "trans")) |>
      dplyr::group_by(symbol, clusters, where) |>
      dplyr::summarise(n_tumors = dplyr::n_distinct(s9_tumor), m = mean(avg_log2FC), .groups = "drop")
    max_n <- max(1L, dplyr::n_distinct(ce$s9_tumor))
    rec_bubble <- function(r, title) {
      top_r <- r |> dplyr::group_by(symbol) |> dplyr::summarise(rr = max(n_tumors), a = mean(abs(m))) |>
        dplyr::arrange(dplyr::desc(rr), dplyr::desc(a)) |> utils::head(n_genes) |> dplyr::pull(symbol)
      if (length(top_r) == 0)
        return(list(plot = ggplot() + theme_void() + labs(title = title, subtitle = "no significant genes"), n = 0))
      p <- r |> dplyr::filter(symbol %in% top_r) |>
        dplyr::mutate(symbol = factor(symbol, levels = rev(top_r)), clusters = factor(clusters, levels = lev)) |>
        ggplot(aes(clusters, symbol, size = n_tumors, fill = m)) +
        geom_point(shape = 21, stroke = 0.3) +
        scale_fill_gradient2(low = "#2166AC", mid = "white", high = "#B2182B", name = "mean log2FC", limits = c(-3, 3), oob = scales::squish) +
        scale_size_area(max_size = 5, limits = c(0, max_n), breaks = seq_len(max_n), labels = seq_len(max_n),
                        name = "tumors significant") +
        scale_x_discrete(drop = FALSE) +
        labs(title = title, x = NULL, y = NULL) +
        theme_minimal(base_size = 8) + theme(axis.text.x = element_text(angle = 60, hjust = 1))
      list(plot = p, n = length(top_r))
    }
    rec_cis <- rec_bubble(dplyr::filter(rec, where == "cis"), "per-tumor Wilcoxon, cis: tumors significant per cluster")
    rec_trans <- rec_bubble(dplyr::filter(rec, where == "trans"), "per-tumor Wilcoxon, outside cis: tumors significant per cluster")
    # clone distribution in each integrated cluster vs the tumor as a whole
    cp <- ce_comp |>
      dplyr::filter(!is.na(s9_group)) |>
      dplyr::group_by(s9_tumor, clusters) |>
      dplyr::summarise(n_with = sum(s9_group == "with"), n_without = sum(s9_group == "without"), .groups = "drop") |>
      dplyr::filter(n_with + n_without > 0) |>
      .s9_composition_test("s9_tumor") |>
      dplyr::mutate(group_id = gid, clusters = factor(clusters, levels = lev))
    comp_list[[gid]] <- cp
    # rows ordered by similarity of their log2 odds ratio profiles (issue #64): complete-linkage hclust
    lor <- cp |> dplyr::transmute(s9_tumor, clusters = as.character(clusters),
                                  l = pmax(pmin(log2_or, .S9_COMP_LOR_CAP), -.S9_COMP_LOR_CAP)) |>
      tidyr::pivot_wider(names_from = clusters, values_from = l, values_fill = 0)
    row_lev <- if (nrow(lor) >= 3) {
      m <- as.matrix(lor[, -1]); rownames(m) <- lor$s9_tumor
      rownames(m)[stats::hclust(stats::dist(m), method = "complete")$order]
    } else sort(lor$s9_tumor)
    cp$s9_tumor <- factor(cp$s9_tumor, levels = rev(row_lev))
    comp_test <- .s9_composition_plot(cp, "s9_tumor", "clone distribution per cluster vs the whole tumor (rows clustered)")
    top <- um("clusters", "clusters") | um("s9_group", "clone") | um("s9_tumor", "tumor")
    # (issue #61) cell-cycle space, clustering tree over resolutions, each tumor's own top genes, cells per clone
    cc <- if (all(c("S.Score", "G2M.Score") %in% names(ce)) && any(!is.na(ce$S.Score))) {
      # factor the data now: an aes() expression is evaluated at print time, after the loop has moved on, so
      # `lev` would be the last group's levels and most cells would be NA (grey)
      cen <- .s9_cc_centroids(ce, lev)
      # centroids (issue #71): diamonds sized by the cluster's share of that clone's cells (log scale, wide
      # range), every one filled with its cluster colour. Clusters with >= 20 cells in both clones get a
      # thick black outline (and an arrow in the shift panel); the others a thin grey one. Clusters with
      # < 5 cells in that clone are not drawn.
      # Proportions floored at 0.5% here: this ggplot2's scale_size() takes no `oob`. Wide size range with
      # the floor near 1%, so 1% clusters are small and 50% ones large; translucent fill so overlapping
      # centroids and the cells under them stay visible (user request, 2026-12-17).
      cen_alpha <- 0.6
      cen_pts <- dplyr::filter(cen$long, n >= 5) |> dplyr::mutate(prop = pmax(prop, 0.005))
      cen$wide$prop_without <- pmax(cen$wide$prop_without, 0.005)
      size_sc <- scale_size(range = c(0.6, 9), trans = "log10", limits = c(0.005, 1),
                            # three keys: with four, the 50% diamond ran into the next row on short pages
                            breaks = c(0.01, 0.1, 0.5), labels = scales::percent,
                            name = "clone's cells\nin cluster (log)",
                            guide = guide_legend(override.aes = list(shape = 23, fill = "grey60", alpha = cen_alpha),
                                                 keyheight = grid::unit(0.75, "cm"), keywidth = grid::unit(0.8, "cm")))
      p_cells <- ggplot(dplyr::mutate(ce[sample(nrow(ce)), ], clusters = factor(clusters, levels = lev),
                                      s9_group = factor(s9_group, c("without", "with"))),
                        aes(S.Score, G2M.Score, color = clusters)) +
        geom_point(size = 0.15, alpha = 0.4) +
        geom_point(data = dplyr::filter(cen_pts, !ok), aes(fill = clusters, size = prop), color = "grey45",
                   shape = 23, stroke = 0.25, alpha = cen_alpha) +
        geom_point(data = dplyr::filter(cen_pts, ok), aes(fill = clusters, size = prop), color = "black",
                   shape = 23, stroke = 0.6, alpha = cen_alpha) +
        facet_wrap(~ s9_group, nrow = 1) +
        scale_color_manual(values = pal, drop = FALSE) +
        scale_fill_manual(values = pal, drop = FALSE, guide = "none") + size_sc +
        labs(title = "cell-cycle space; diamonds = cluster centroids\n(thin grey outline: < 20 cells in a clone)", color = NULL) +
        theme_minimal(base_size = 8) + guides(color = leg_guide(length(lev))) + leg_theme
      p_shift <- if (nrow(cen$wide)) {
        # small diamonds of their own scale under the arrows: at panel F's sizes they hid the arrows
        ggplot(cen$wide, aes(color = clusters)) +
          geom_point(aes(S_without, G2M_without, size = prop_without), shape = 5, stroke = 0.6) +
          geom_segment(aes(x = S_without, y = G2M_without, xend = S_with, yend = G2M_with),
                       arrow = grid::arrow(length = grid::unit(0.2, "cm"), type = "closed"), linewidth = 0.6) +
          scale_color_manual(values = pal, drop = FALSE) +
          scale_size(range = c(0.4, 4.5), trans = "log10", limits = c(0.005, 1)) +
          scale_x_continuous(expand = expansion(mult = 0.12)) + scale_y_continuous(expand = expansion(mult = 0.12)) +
          labs(title = "centroid shift:\nwithout -> with", x = "S.Score", y = "G2M.Score") +
          theme_minimal(base_size = 8) + theme(legend.position = "none")
      } else ggplot() + theme_void() + labs(title = "centroid shift: no cluster with >= 20 cells per clone")
      p_cells + p_shift + plot_layout(widths = c(2, 1))
    } else ggplot() + theme_void() + labs(title = "cell-cycle scores not in the cells table")
    rcols <- grep("^integrated_snn_res\\.", names(ce), value = TRUE)
    tree <- if (length(rcols) >= 2 && requireNamespace("clustree", quietly = TRUE)) {
      keep_r <- rcols[as.numeric(sub(".*_res\\.", "", rcols)) <= 1]
      suppressMessages(clustree::clustree(as.data.frame(ce[, keep_r]), prefix = "integrated_snn_res.",
                                          node_size_range = c(2, 7), edge_width = 0.6)) +
        labs(title = "clustering tree, integrated_snn_res 0.2-1.0") +
        # three legends (resolution, count, size) side by side and small: stacked, they were taller than
        # this row and spilled up over panel E's legends (issue #67, page_16q_vs_diploid)
        theme(legend.position = "right", legend.box = "horizontal",
              legend.key.size = grid::unit(0.3, "cm"), legend.text = element_text(size = 6),
              legend.title = element_text(size = 7),
              plot.title = element_text(size = 9, margin = margin(l = 14)))
    } else ggplot() + theme_void() + labs(title = "clustering tree: no stored resolutions")
    # keep the tree's own legends (its node-size legend was collected next to E; issue #64)
    tree <- patchwork::wrap_elements(full = tree)
    ptg <- dplyr::filter(pt, group_id == gid) |>
      dplyr::mutate(column = factor(clusters, levels = lev), s9_tumor = unname(tmap[s9_tumor]))
    # L (issue #64): genes significant with the same sign in >= 2 tumors in one cluster (intersection),
    # ranked by that tumor count, then mean |log2FC|
    g_focus <- ptg |>
      dplyr::filter(!is.na(p_val_adj), p_val_adj <= .S9_P_ADJ_MAX, location != "unmapped") |>
      dplyr::group_by(symbol, clusters, up = avg_log2FC > 0) |>
      dplyr::summarise(nt = dplyr::n_distinct(s9_tumor), a = mean(abs(avg_log2FC)), .groups = "drop") |>
      dplyr::filter(nt >= 2) |>
      dplyr::group_by(symbol) |> dplyr::summarise(nt = max(nt), a = max(a), .groups = "drop") |>
      dplyr::arrange(dplyr::desc(nt), dplyr::desc(a)) |> utils::head(n_genes) |> dplyr::pull(symbol)
    focus <- if (length(g_focus)) {
      dplyr::filter(ptg, symbol %in% g_focus) |>
        .s9_bubble(g_focus, "genes significant (same direction) in >= 2 tumors in a cluster: per-tumor Wilcoxon by cluster") +
        facet_grid(~ s9_tumor, scales = "free_x", space = "free_x")
    } else ggplot() + theme_void() + labs(title = "per-tumor Wilcoxon: no gene significant in >= 2 tumors in the same cluster")
    in_ce <- unique(if ("s9_sample" %in% names(ce) && !all(is.na(ce$s9_sample))) ce$s9_sample else ce$s9_tumor)
    ncell <- ce |> dplyr::count(s9_tumor, s9_key, s9_group) |>
      tidyr::pivot_wider(names_from = s9_group, values_from = n, values_fill = 0)
    ncell_txt <- paste(sprintf("%s: %s with / %s without", ncell$s9_key, ncell$with, ncell$without), collapse = "; ")
    pb_row <- .s9_bubble(pb_cis, gc_, "pseudobulk: cis in >= 1 tumor", "log2FoldChange", "padj") |
      .s9_bubble(pb_trans, gt_, "pseudobulk: outside cis", "log2FoldChange", "padj")
    rec_row <- rec_cis$plot | rec_trans$plot
    # pooled Wilcoxon (issue #63): the integration as one sample, same gene rule as the pseudobulk rows
    pog <- dplyr::filter(po, group_id == gid, clusters != "all", !is.na(chr)) |>
      dplyr::mutate(column = factor(clusters, levels = lev))
    po_cis <- dplyr::filter(pog, n_tumors_cis > 0); po_trans <- dplyr::filter(pog, n_tumors_cis == 0 | is.na(n_tumors_cis))
    gpc <- .s9_pick_genes(po_cis, n_genes, !gain); gpt <- .s9_pick_genes(po_trans, n_genes, TRUE)
    po_row <- if (nrow(pog)) {
      .s9_bubble(po_cis, gpc, "pooled Wilcoxon (integration as one sample): cis in >= 1 tumor") |
        .s9_bubble(po_trans, gpt, "pooled Wilcoxon (integration as one sample): outside cis")
    } else ggplot() + theme_void() + labs(title = "pooled Wilcoxon: not run for this group")
    n_po <- max(length(gpc), length(gpt), 8)
    pvp[[gid]] <- .s9_pooled_vs_pseudobulk(dplyr::filter(po, group_id == gid), pbg)
    n_pb <- max(length(gc_), length(gt_), 8); n_rec <- max(rec_cis$n, rec_trans$n, 8)
    h_comp <- max(1.1, 0.09 * dplyr::n_distinct(ce$s9_tumor) + 0.5)
    # the cell-cycle block is one panel (F) so the later letters stay as before; pooled rows come last (M, N)
    plots[[gid]] <- (top / (comp | comp_test) / (patchwork::wrap_elements(full = cc) | tree) / pb_row / rec_row / focus / po_row) +
      plot_layout(heights = c(1.2, h_comp, 1.1, 0.04 * n_pb + 0.4, 0.04 * n_rec + 0.4, 0.04 * max(length(g_focus), 3) + 0.25,
                              0.04 * n_po + 0.4)) +
      plot_annotation(
        title = paste("S9 clone-pair integration:", g$group_label[1]),
        subtitle = stringr::str_wrap(paste0(
          paste(sprintf("%s it%d %s", g$sample, g$iteration, g$pair)[g$sample %in% in_ce], collapse = "; "),
          if (any(!g$sample %in% in_ce))
            paste0("   (left out, < 20 cells in a clone: ", paste(g$sample[!g$sample %in% in_ce], collapse = ", "), ")"),
          if (!is.null(.S9_INTEGRATION_SETTINGS[[gid]]))
            paste0("   Integration: ", toupper(.S9_INTEGRATION_SETTINGS[[gid]]$reduction %||% "cca"), " anchors, ",
                   .S9_INTEGRATION_SETTINGS[[gid]]$dims %||% 30, " dims (other groups: CCA, 30; issue #67)."),
          if (any(grepl("+", ce$s9_tumor, fixed = TRUE)))
            paste0("   Same patient, one tumor (issue #63): ", paste(unique(grep("+", ce$s9_tumor, fixed = TRUE, value = TRUE)), collapse = ", ")),
          if (length(no_ref))
            paste0("   No usable diploid clone, compared with the pooled diploid cells of the other samples",
                   if (any(ce$s9_tumor == "composite")) " (composite diploid)" else "", ": ", paste(no_ref, collapse = ", ")),
          if (!is.null(cx) && any(cx$key %in% g$key & nzchar(tidyr::replace_na(cx$nonrb_focal, ""))))
            paste0("   Focal non-RB co-acquisitions (caveat): ",
                   paste(with(cx[cx$key %in% g$key & nzchar(tidyr::replace_na(cx$nonrb_focal, "")), ],
                              sprintf("%s %s", .s9_short_tumor(stringr::str_extract(key, paste0("^(", .S9_SAMPLE_RE, ")"))), nonrb_focal)),
                         collapse = "; ")),
          # endpoint groups are exempt from the complexity rule: list every non-focal non-RB event (issue #64)
          if (!is.null(cx) && g$group_kind[1] == "endpoint" && any(cx$key %in% g$key & nzchar(tidyr::replace_na(cx$nonrb_events, ""))))
            paste0("   Non-RB SCNAs between initial and final clone (caveat; endpoints exempt from the complexity rule): ",
                   paste(with(cx[cx$key %in% g$key & nzchar(tidyr::replace_na(cx$nonrb_events, "")), ],
                              sprintf("%s %s", .s9_short_tumor(stringr::str_extract(key, paste0("^(", .S9_SAMPLE_RE, ")"))), nonrb_events)),
                         collapse = "; ")),
          "\nCells (only the pair's two clones): ", ncell_txt), 150),
        tag_levels = "A",
        caption = stringr::str_wrap(paste0(
          "Each tumor contributes only the two clones of its S9 pair (CCA integration, seuratTools). Clusters ",
          if ("resolution" %in% names(ce)) ce$resolution[1] else "integrated_snn_res.0.4", ", phase-labelled. ",
          "(A-C) UMAP coloured by cluster, clone and tumor (tumors by the last 3 digits of their SRX IDs). ",
          "(D) Cluster composition of each tumor's two clones; strip = tumor, cells with / without. ",
          "(E) Per tumor x cluster, Fisher test of clone (with / without) x (this cluster / rest of the tumor's cells), BH within tumor; ",
          "fill = log2 odds ratio (red = the clone with the SCNA over-represented), size = -log10 p adj, black outline = p adj <= 0.05; ",
          "rows ordered by similarity (hierarchical clustering of the log2 odds ratios). ",
          "(F) Cell-cycle space: S vs G2M score per cell, by clone; diamonds = mean scores (centroids) of each cluster with ",
          ">= 5 cells in that clone, sized by the share of the clone's cells in the cluster on a log scale (thin grey outline = < 20 cells in a clone); right, arrows from the without ",
          "to the with centroid of each cluster with >= 20 cells per clone. ",
          "(G) Clustering tree of the integration over resolutions 0.2-1.0. ",
          "(H, I) Pseudobulk: per cluster with >= 2 tumors having >= 20 cells per clone, counts summed per tumor x clone, DESeq2 ~ tumor + group; ",
          "column label n = tumors. (H) genes inside a differing segment of >= 1 tumor (cis); (I) genes outside every tumor's segments. ",
          "Gene selection: significant (p adj <= 0.1; no fold-change cutoff) in >= 1 cluster, ranked by the number of clusters where significant, then mean |log2FC|; ",
          "top ", n_genes, if (gain) " in H" else paste0(" (", n_genes / 2, " up, ", n_genes / 2, " down) in H"),
          ", top ", n_genes / 2, " up and ", n_genes / 2, " down in I. Rows ordered by mean log2FC across clusters, highest at the top. ",
          "Fill = log2FC (positive = higher with the SCNA), size = -log10 p adj; only significant values are shown (p adj <= 0.1). ",
          "(J, K) Per-tumor Wilcoxon in each cluster with >= 20 cells per clone, (J) cis and (K) outside cis in that tumor. ",
          "Gene selection: significant (p adj <= 0.1; no fold-change cutoff) in >= 1 tumor x cluster; ranked by the most tumors significant in any one cluster, ",
          "then mean |log2FC|; top ", n_genes, ", rows in that rank order, highest at the top. Size = tumors significant in the cluster, ",
          "fill = their mean log2FC. (L) Genes significant (p adj <= 0.1) with the same direction in >= 2 tumors in the same cluster, ",
          "top ", n_genes, " by that number of tumors, then mean |log2FC|; shown per tumor and cluster (Wilcoxon). ",
          "(M, N) Pooled Wilcoxon: all cells of the cluster, the integration taken as one sample (no tumor term; cells as replicates, so ",
          "p values are smaller than the pseudobulk's), clusters with >= 20 cells per clone over all tumors; (M) cis in >= 1 tumor, ",
          "(N) outside cis; genes and encoding as in H, I."), 180),
        theme = theme(plot.caption = element_text(hjust = 0)))
    sizes[[gid]] <- c(16, 7.8 + 2.4 * (h_comp - 0.7) + 0.12 * (n_pb + n_rec + max(length(g_focus), 3) + n_po) + 7.4)
    summ[[gid]] <- pbg |>
      dplyr::filter(!is.na(padj), padj <= .S9_P_ADJ_MAX, abs(log2FoldChange) >= .S9_MIN_LOG2FC) |>
      dplyr::filter(!is.na(chr)) |>
      dplyr::mutate(where = ifelse(n_tumors_cis > 0, "cis", "trans"), dir = ifelse(log2FoldChange > 0, "up", "down")) |>
      dplyr::count(group_id, clusters, n_tumors, where, dir) |>
      tidyr::pivot_wider(names_from = c(where, dir), values_from = n, names_prefix = "n_sig_pb_", values_fill = 0)
  }
  out <- .s9_save_pages(plots, sizes, out_prefix)
  writexl::write_xlsx(list(
    readme = tibble::tibble(note = c(
      "S9 clone-pair integrations (numbatHelpers integrate_s9_group / s9_integrated_cluster_diffex; targets s9_integrated_*).",
      "Groups: each S9 page with >= 2 tumors (page_*), and each RB SCNA acquired without another RB SCNA (alone_*); variant_*: an alone group with some tumors left out (#67). One pair per tumor.",
      "Clusters: integrated_snn_res.0.4, phase-labelled. per_tumor: Wilcoxon per (cluster, tumor) with >= 20 cells per clone.",
      "pseudobulk: DESeq2 ~ tumor + group per cluster with >= 2 such tumors; 'all' = all cells. n_tumors_cis = tumors where the gene is cis.",
      "cluster_composition: per tumor x integrated cluster, Fisher test of clone (with/without) x (cluster/rest of the tumor); BH within tumor; significant at p adj <= 0.05.",
      "pooled: Wilcoxon on all cells of a cluster (integration as one sample, no tumor term), clusters with >= 20 cells per clone over all tumors; 'all' = all cells.",
      "pooled_vs_pseudobulk: per cluster tested by both, genes significant (p adj <= 0.1) in both / pooled only / pseudobulk only, and the Spearman rho of log2FC over genes tested by both.",
      "Full tables: results/fig_s9_t1e5/integrated/<group_id>_{per_tumor,pseudobulk,pooled,counts}.csv; objects: output/seurat/integrated_s9/.")),
    groups = groups |> dplyr::select(group_id, group_label, group_kind, sample, iteration, pair, acquired, page, background, key),
    cells_per_cluster = ct,
    cluster_composition = dplyr::bind_rows(comp_list) |> dplyr::mutate(clusters = as.character(clusters)),
    pseudobulk_sig_counts = dplyr::bind_rows(summ),
    pseudobulk_significant = pb |> dplyr::filter(!is.na(padj), padj <= .S9_P_ADJ_MAX, abs(log2FoldChange) >= .S9_MIN_LOG2FC) |>
      dplyr::arrange(group_id, clusters, padj),
    pooled_significant = po |> dplyr::filter(!is.na(p_val_adj), p_val_adj <= .S9_P_ADJ_MAX) |>
      dplyr::arrange(group_id, clusters, p_val_adj),
    pooled_vs_pseudobulk = dplyr::bind_rows(pvp)),
    xlsx)
  c(out, xlsx)
}
