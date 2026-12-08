# Pathway meta-analysis toolkit: GSEA per unit of any diffex, Stouffer over clusters and tumors, a null from
# control comparisons, gene-set modules and a depth flag. First used by the Fig. S9 pathway analysis
# (external_rb_scrnaseq_proj/src/fig_s9_pathways_by_cluster.R).
#
# Input to pw_gsea_units(): one row per gene per unit, with the columns of pw_from_seurat() / pw_from_deseq()
# (symbol, log2FC, p, stat, detect, keep) plus the unit columns (by convention acquired = contrast label,
# tumor, key = comparison id, clusters, phase_level, location = "cis" / "trans").
# GSEA output columns used downstream: pathway, NES, pval, padj, the unit columns.

#' Standardize a per-cell (Seurat FindMarkers) diffex table for pathway ranking
#'
#' @param de Data frame with avg_log2FC, p_val, pct.1, pct.2
#' @param min_pct Genes detected in fewer than this share of both groups are not ranked (lfc ranking)
#' @return `de` plus log2FC, p, stat (NA: no replicate-aware statistic), detect (log10 mean pct, the x of the
#'   dosage trend) and keep
#' @export
pw_from_seurat <- function(de, min_pct = 0.1) {
  dplyr::mutate(de, log2FC = avg_log2FC, p = p_val, stat = NA_real_,
                detect = log10((pct.1 + pct.2) / 2), keep = pmax(pct.1, pct.2) >= min_pct)
}

#' Standardize a pseudobulk DESeq2 results table for pathway ranking
#'
#' @param res Data frame with log2FoldChange, pvalue, stat, baseMean
#' @return `res` plus log2FC, p, stat (Wald), detect (log10 baseMean + 1) and keep (all TRUE)
#' @export
pw_from_deseq <- function(res) {
  dplyr::mutate(res, log2FC = log2FoldChange, p = pvalue, detect = log10(baseMean + 1), keep = TRUE)
}

#' Residual of y from its loess trend on x (deviation from the dosage trend)
#'
#' @param y,x Numeric vectors (e.g. log2FC and detection)
#' @return Residuals; NA where y or x is not finite. Median-centred if 5-49 genes, all NA below 5
#' @export
pw_dosage_residual <- function(y, x) {
  ok <- is.finite(y) & is.finite(x)
  out <- rep(NA_real_, length(y))
  if (sum(ok) >= 50) out[ok] <- stats::residuals(stats::loess(y[ok] ~ x[ok], span = 0.75, degree = 1))
  else if (sum(ok) >= 5) out[ok] <- y[ok] - stats::median(y[ok])
  out
}

#' Gene ranking statistic of one unit
#'
#' With a replicate-aware statistic (pseudobulk `stat` present): trans = stat; cis = log2FC residual on
#' detect ("lfc") or stat ("wilcox"). Per-cell tables: "lfc" = log2FC of kept genes (cis: its residual on
#' detect); "wilcox" = sign(log2FC) x -log10(p).
#'
#' @param d One unit's rows, standardized by pw_from_seurat() or pw_from_deseq()
#' @param location "cis" or "trans"
#' @param method "lfc" (default) or "wilcox"
#' @return Numeric vector, one per row of d
#' @export
pw_rank <- function(d, location, method = c("lfc", "wilcox")) {
  method <- match.arg(method)
  if (nrow(d) && all(!is.na(d$stat))) {
    if (method == "lfc" && location == "cis") return(pw_dosage_residual(d$log2FC, d$detect))
    return(d$stat)
  }
  if (method == "wilcox") return(sign(d$log2FC) * -log10(pmax(d$p, 1e-300)))
  s <- dplyr::if_else(d$keep, d$log2FC, NA_real_)
  if (location == "cis") s <- pw_dosage_residual(s, d$detect)
  s
}

#' MSigDB Hallmark plus Reactome gene sets
#' @return Named list of gene symbol vectors
#' @export
pw_gene_sets <- function() {
  h <- msigdbr::msigdbr(species = "Homo sapiens", collection = "H")
  r <- msigdbr::msigdbr(species = "Homo sapiens", collection = "C2", subcollection = "CP:REACTOME")
  g <- dplyr::distinct(dplyr::bind_rows(h, r), gs_name, gene_symbol)
  split(g$gene_symbol, g$gs_name)
}

#' Short pathway label and collection of an MSigDB set name
#' @param x Set names
#' @export
pw_short_name <- function(x) {
  x |> stringr::str_remove("^(HALLMARK|REACTOME)_") |> stringr::str_replace_all("_", " ") |> stringr::str_trunc(60)
}
#' @rdname pw_short_name
#' @export
pw_collection <- function(x) dplyr::if_else(stringr::str_starts(x, "HALLMARK_"), "Hallmark", "Reactome")

#' fgsea on one ranking
#'
#' @param stats Named numeric ranking (non-finite and duplicated names dropped)
#' @param sets Gene sets (restricted to the ranked genes)
#' @param min_size,max_size Set size limits after restriction
#' @param nproc fgsea workers
#' @return Tibble pathway, size, NES, pval, padj, leading_edge (first 15); NULL if < 30 genes or no set
#' @export
pw_fgsea <- function(stats, sets, min_size, max_size = 500, nproc = 1) {
  stats <- stats[is.finite(stats)]
  stats <- stats[!duplicated(names(stats))]
  if (length(stats) < 30) return(NULL)
  sets <- lapply(sets, intersect, names(stats))
  sets <- sets[lengths(sets) >= min_size & lengths(sets) <= max_size]
  if (!length(sets)) return(NULL)
  set.seed(1)
  res <- suppressWarnings(fgsea::fgsea(sets, stats, minSize = min_size, maxSize = max_size, nproc = nproc))
  tibble::as_tibble(res) |>
    dplyr::transmute(pathway, size, NES, pval, padj,
                     leading_edge = purrr::map_chr(leadingEdge, ~ paste(utils::head(.x, 15), collapse = ";")))
}

#' GSEA for every unit of a standardized diffex table
#'
#' @param d Standardized table (pw_from_seurat() / pw_from_deseq()) with a `location` column
#' @param sets Gene sets
#' @param unit_cols Columns that identify a unit besides `location` (every distinct combination is one unit)
#' @param min_size Named minimum set size per location, e.g. c(cis = 5, trans = 10)
#' @param method Ranking, see pw_rank()
#' @param max_size,nproc See pw_fgsea()
#' @return fgsea rows with the unit columns and location
#' @export
pw_gsea_units <- function(d, sets, unit_cols, min_size = c(cis = 5, trans = 10), method = "lfc",
                          max_size = 500, nproc = 1) {
  cols <- c(unit_cols, "location")
  grp <- dplyr::group_by(d, dplyr::across(dplyr::all_of(cols)))
  keys <- dplyr::group_keys(grp)
  parts <- dplyr::group_split(grp)
  message("GSEA: ", nrow(keys), " units")
  purrr::map_dfr(seq_len(nrow(keys)), function(i) {
    u <- parts[[i]]; loc <- keys$location[i]
    res <- pw_fgsea(stats::setNames(pw_rank(u, loc, method), u$symbol), sets, min_size[[loc]], max_size, nproc)
    if (is.null(res)) return(NULL)
    dplyr::bind_cols(res, keys[rep(i, nrow(res)), ])
  })
}

#' Stouffer combination of unit z over clusters, per phase type and pooled
#'
#' Unit z = sign(NES) x qnorm(p / 2). Combined over the rows of each group of `by` x `level`, and over `by`
#' alone (level = `pooled`).
#'
#' @param g GSEA rows with NES, pval and the `by` and `level` columns
#' @param by Grouping columns, e.g. c("location", "acquired", "tumor", "pathway")
#' @param level Phase-type column
#' @param pooled Label of the pooled level
#' @return Tibble of `by`, `level`, z
#' @export
pw_stouffer <- function(g, by, level = "phase_level", pooled = "any") {
  g <- dplyr::mutate(g, z = sign(NES) * stats::qnorm(pmax(pval, 1e-300) / 2, lower.tail = FALSE))
  dplyr::bind_rows(
    g |> dplyr::group_by(dplyr::across(dplyr::all_of(c(by, level)))) |>
      dplyr::summarise(z = sum(z) / sqrt(dplyr::n()), .groups = "drop"),
    g |> dplyr::group_by(dplyr::across(dplyr::all_of(by))) |>
      dplyr::summarise(z = sum(z) / sqrt(dplyr::n()), .groups = "drop") |>
      dplyr::mutate(!!level := pooled))
}

#' Control null of meta Z: draws of the same number of control tumors
#'
#' For each row of `m` (trans), the meta Z of `n_tumors` control tumors drawn with replacement (one random
#' control comparison per drawn tumor), `n_null` draws. p_null = share at least as extreme in the same
#' direction; null_q95 = 95th percentile of |null Z|.
#'
#' @param m Meta rows: location, phase_level, pathway, n_tumors, Z
#' @param cz Control z per comparison: key, tumor, phase_level, pathway, z (pw_stouffer() by key)
#' @param n_null Draws
#' @param seed Seed
#' @return `m` with p_null and null_q95
#' @export
pw_null_p <- function(m, cz, n_null = 2000, seed = 1) {
  m$p_null <- NA_real_; m$null_q95 <- NA_real_
  if (is.null(cz) || !nrow(cz)) return(m)
  set.seed(seed)
  for (ph in intersect(unique(m$phase_level), unique(cz$phase_level))) {
    c1 <- dplyr::filter(cz, phase_level == ph)
    zc <- c1 |> dplyr::select(key, pathway, z) |>
      tidyr::pivot_wider(names_from = pathway, values_from = z, values_fill = 0)
    km <- as.matrix(zc[, -1]); rownames(km) <- zc$key
    by_tumor <- purrr::map(split(c1$key, c1$tumor), unique)
    sel <- which(m$location == "trans" & m$phase_level == ph & m$pathway %in% colnames(km))
    for (tn in unique(m$n_tumors[sel])) {
      S <- matrix(0, n_null, nrow(km), dimnames = list(NULL, rownames(km)))
      for (b in seq_len(n_null)) {
        ks <- purrr::map_chr(sample(names(by_tumor), tn, replace = TRUE),
                             ~ { x <- by_tumor[[.x]]; x[sample.int(length(x), 1)] })
        for (k in ks) S[b, k] <- S[b, k] + 1
      }
      zn <- (S %*% km) / sqrt(tn)
      for (i in sel[m$n_tumors[sel] == tn]) {
        v <- zn[, m$pathway[i]]
        m$p_null[i] <- (1 + if (m$Z[i] >= 0) sum(v >= m$Z[i]) else sum(v <= m$Z[i])) / (n_null + 1)
        m$null_q95[i] <- unname(stats::quantile(abs(v), 0.95))
      }
    }
  }
  m
}

#' Gene-set modules: sets overlapping at Jaccard >= `jaccard` (average linkage)
#'
#' @param pathways Set names
#' @param sets Gene sets (pw_gene_sets())
#' @param jaccard Overlap threshold
#' @return Tibble pathway, module, rp_share (share of ribosomal-protein genes), module_size
#' @export
pw_modules <- function(pathways, sets, jaccard = 0.35) {
  sets <- sets[unique(pathways)]
  genes <- sort(unique(unlist(sets)))
  m <- Matrix::sparseMatrix(i = match(unlist(sets), genes), j = rep(seq_along(sets), lengths(sets)), x = 1,
                            dims = c(length(genes), length(sets)), dimnames = list(genes, names(sets)))
  inter <- as.matrix(Matrix::crossprod(m))
  sz <- Matrix::colSums(m)
  jac <- inter / (outer(sz, sz, "+") - inter)
  mod <- if (length(sets) > 1) stats::cutree(stats::hclust(stats::as.dist(1 - jac), method = "average"), h = 1 - jaccard) else 1L
  tibble::tibble(pathway = names(sets), module = as.integer(mod),
                 rp_share = purrr::map_dbl(sets, ~ mean(stringr::str_detect(.x, "^RP[LS][0-9]+[AXYL]?[0-9]*$")))) |>
    dplyr::group_by(module) |> dplyr::mutate(module_size = dplyr::n()) |> dplyr::ungroup()
}

#' Per-unit clone differences in depth, percent.mt and G2M score
#'
#' @param qc Per key x clusters x group ("with"/"without") medians: cells, nCount_RNA, percent.mt, G2M.Score
#' @return Tibble key, clusters, depth_log2, d_percent_mt, d_g2m
#' @export
pw_unit_qc <- function(qc) {
  qc |> dplyr::select(key, clusters, group, cells, nCount_RNA, percent.mt, G2M.Score) |>
    tidyr::pivot_wider(names_from = group, values_from = c(cells, nCount_RNA, percent.mt, G2M.Score)) |>
    dplyr::transmute(key, clusters, depth_log2 = log2(nCount_RNA_with / nCount_RNA_without),
                     d_percent_mt = percent.mt_with - percent.mt_without, d_g2m = G2M.Score_with - G2M.Score_without)
}

#' Depth link of each pathway: Spearman of unit NES with the clones' depth ratio
#'
#' @param g GSEA rows (key, clusters, location, pathway, NES)
#' @param qc pw_unit_qc() output
#' @param min_units Pathways with fewer QC-matched units are skipped
#' @return Tibble location, pathway, rho_depth, rho_mt, n_units_qc
#' @export
pw_depth_link <- function(g, qc, min_units = 20) {
  g |> dplyr::inner_join(qc, by = c("key", "clusters")) |>
    dplyr::group_by(location, pathway) |> dplyr::filter(dplyr::n() >= min_units) |>
    dplyr::summarise(rho_depth = stats::cor(NES, depth_log2, method = "spearman", use = "complete.obs"),
                     rho_mt = stats::cor(NES, d_percent_mt, method = "spearman", use = "complete.obs"),
                     n_units_qc = dplyr::n(), .groups = "drop")
}

#' Meta-analysis of per-tumor pathway GSEA with a control null
#'
#' Per tumor, Stouffer over its clusters of a phase type ("any" = all); per contrast (`acquired`), Stouffer over
#' tumors with equal weights: Z, p_meta, BH within contrast x location x phase type. Trans rows get p_null
#' from the control comparisons (pw_null_p()). Classes: not significant / single tumor / generic (inside
#' control null) / shared (>= 2 contrasts beat the null) / significant (cis; no null) / significant (no null) /
#' SCNA-specific. Modules (pw_modules()) and the depth link (pw_depth_link()) are joined.
#'
#' @param pt Per-tumor GSEA rows (location, acquired, tumor, key, clusters, phase_level, pathway, NES, pval)
#' @param ctrl Control GSEA rows (same columns) or NULL
#' @param qc pw_unit_qc() output or NULL
#' @param sets Gene sets, for the modules
#' @param padj_max,p_null_max Significance and null thresholds
#' @param n_null Null draws
#' @param jaccard Module overlap threshold
#' @param depth_rho |rho_depth| at or above which a pathway is depth_linked
#' @return One row per location x acquired x phase_level x pathway
#' @export
pw_meta <- function(pt, ctrl = NULL, qc = NULL, sets, padj_max = 0.1, p_null_max = 0.05, n_null = 2000,
                    jaccard = 0.35, depth_rho = 0.3) {
  m <- pw_stouffer(pt, c("location", "acquired", "tumor", "pathway")) |>
    dplyr::group_by(location, acquired, phase_level, pathway) |>
    dplyr::summarise(n_tumors = dplyr::n(), n_up = sum(z > 0), Z = sum(z) / sqrt(dplyr::n()), .groups = "drop") |>
    dplyr::mutate(p_meta = 2 * stats::pnorm(-abs(Z))) |>
    dplyr::group_by(location, acquired, phase_level) |>
    dplyr::mutate(padj_meta = stats::p.adjust(p_meta, "BH")) |> dplyr::ungroup()
  has_ctrl <- !is.null(ctrl) && nrow(ctrl) > 0
  cz <- if (has_ctrl) pw_stouffer(ctrl, c("location", "acquired", "tumor", "key", "pathway")) else NULL
  m <- pw_null_p(m, cz, n_null)
  if (!is.null(cz)) {
    cm <- cz |> dplyr::group_by(phase_level, pathway) |>
      dplyr::summarise(n_control_tumors = dplyr::n_distinct(tumor), control_Z = sum(z) / sqrt(dplyr::n()), .groups = "drop")
    m <- dplyr::left_join(m, cm, by = c("phase_level", "pathway"))
  }
  if (!is.null(qc)) m <- dplyr::left_join(m, pw_depth_link(dplyr::bind_rows(pt, if (has_ctrl) ctrl), qc),
                                          by = c("location", "pathway"))
  for (cn in c("rho_depth", "rho_mt", "n_units_qc", "n_control_tumors", "control_Z"))
    if (!cn %in% names(m)) m[[cn]] <- NA_real_
  m |> dplyr::left_join(pw_modules(m$pathway, sets, jaccard), by = "pathway") |>
    dplyr::mutate(collection = pw_collection(pathway), label = pw_short_name(pathway),
                  dir = dplyr::if_else(Z > 0, "up", "down"),
                  beats = padj_meta <= padj_max & n_tumors >= 2 &
                    (location == "cis" | is.na(p_null) | p_null <= p_null_max)) |>
    dplyr::group_by(location, phase_level, pathway, dir) |> dplyr::mutate(n_scna_beats = sum(beats)) |> dplyr::ungroup() |>
    dplyr::mutate(class = dplyr::case_when(padj_meta > padj_max ~ "not significant",
                                           n_tumors < 2 ~ "single tumor",
                                           location == "trans" & !is.na(p_null) & p_null > p_null_max ~ "generic (inside control null)",
                                           n_scna_beats >= 2 ~ "shared (>= 2 SCNAs)",
                                           location == "cis" ~ "significant (cis; no null)",
                                           is.na(p_null) ~ "significant (no null)",
                                           TRUE ~ "SCNA-specific"),
                  depth_linked = !is.na(rho_depth) & abs(rho_depth) >= depth_rho) |>
    dplyr::group_by(location, acquired, phase_level, module, dir) |>
    dplyr::mutate(module_rank = rank(p_meta, ties.method = "first"), module_n_sig = sum(padj_meta <= padj_max)) |>
    dplyr::ungroup() |>
    dplyr::arrange(location, acquired, phase_level, p_meta)
}
