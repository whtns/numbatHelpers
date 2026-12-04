#' Integrate samples restricted to the clones of one SCNA
#'
#' Reads the objects, keeps the two clones of the `scna_of_interest` comparison in each (via
#'   [subset_seu_by_clones()]), integrates them with seuratTools and re-clusters.
#'
#' @param seu_paths Character vector (or list) of Seurat `.rds` paths; sample ids are parsed
#'   from the `SRR`/`SRX` accession in each path.
#' @param scna_of_interest SCNA (e.g. `"1q"`, `"16q"`) whose clone comparison is used.
#' @param clone_comparisons Named list (per sample) of clone comparisons such as `"2_v_1_1q+"`.
#' @param ... Passed on to the underlying function.
#' @return The path of the saved integrated object.
#' @family integration
#' @export
integration_by_scna_clones <- function(seu_paths, scna_of_interest = "1q", clone_comparisons, ...){
	seus <- seu_paths |> 
		set_names()  |> 
		set_names(str_extract, "SR[RX][0-9]+")
	
	seus <- seus |> 
		map(readRDS) |>
		imap(add_scna_labels)

	seus <- imap(seus,
		subset_seu_by_clones, scna_of_interest = scna_of_interest, clone_comparisons = clone_comparisons, ...)

	# per-sample clusterings mean nothing after integration, and samples carry different
	# resolution sets (0.2-0.6 vs 0.2-2.0), so the merged columns are partly NA and break
	# seuratTools' presto marker step; the integrated object is reclustered below
	seus <- map(seus, function(seu) {
		seu@meta.data <- seu@meta.data[, !grepl("_snn_res\\.", colnames(seu@meta.data)), drop = FALSE]
		seu
	})

	integrated_seu <- seuratTools::integration_workflow(seus, find_markers = FALSE)

	seu_path <- tempfile(pattern = paste0("integrated_", scna_of_interest, "_"), tmpdir = "output/seurat", fileext = "_filtered_seu.rds")

	integrated_seu <- ScaleData(integrated_seu)
	integrated_seu <- seurat_reduce_dimensions(integrated_seu)
	integrated_seu <- seurat_cluster(integrated_seu, resolution = seq(0.2, 2.0, by = 0.2), seurat_assay = "integrated")

	scna_string <- 
		c("1q" = "1q+",
		"2p" = "2p+",
		"6p" = "6p+",
		"16q" = "16q-")[scna_of_interest]

	# integrated_seu$scna <- 
	integrated_seu$scna <- factor(ifelse(scna_label_has(integrated_seu$scna, scna_string), "w_scna", "wo_scna"), levels = c("wo_scna", "w_scna"))
	
	seus <- integrated_seu  |> 
	SplitObject(split.by = "batch")

	seus <- map(seus, function(seu) {
		colnames(seu) <- str_remove(colnames(seu), "_.*")
		seu
	})  |> 
	map(~add_hash_metadata(seu = .x))

	add_batch_hash_metadata(seu = integrated_seu, filepath = seu_path)

	return(seu_path)
}

#' Keep the two clones of an SCNA comparison
#'
#' Subsets `seu` to the two clones named in the `scna_of_interest` comparison of `sample_id`
#'   and optionally to cells passing `filter_expr`.
#'
#' @param seu A Seurat object.
#' @param sample_id Sample identifier (e.g. `"SRX10264523"`).
#' @param scna_of_interest SCNA (e.g. `"1q"`, `"16q"`) whose clone comparison is used.
#' @param clone_comparisons Named list (per sample) of clone comparisons such as `"2_v_1_1q+"`.
#' @param filter_expr Optional expression (string) evaluated in `seu@meta.data`.
#' @return The subset Seurat object.
#' @family integration
#' @export
subset_seu_by_clones <- function(seu, sample_id, scna_of_interest = "1q", clone_comparisons, filter_expr = NULL){
		# only the comparisons for this SCNA; "_6p" cannot match "_16p"
		clone_comparisons <- names(clone_comparisons[[sample_id]]) |>
			str_subset(fixed(paste0("_", scna_of_interest)))
		if (length(clone_comparisons) == 0) {
			stop("no ", scna_of_interest, " comparison for ", sample_id, " in clone_comparisons")
		}
		retained_clones <- str_match(clone_comparisons, "^([0-9]+)_v_([0-9]+)")[, 2:3, drop = FALSE]

		mode(retained_clones) <- "integer"

		retained_clones <- retained_clones[which.min(rowSums(retained_clones)),]

		seu <- seu[, seu$clone_opt %in% retained_clones]

        # optionally subset the Seurat object by filter expression string (evaluated in @meta.data)
        if (!is.null(filter_expr)) {
            keep_cells <- tryCatch({
            rlang::eval_tidy(rlang::parse_expr(filter_expr), data = seu@meta.data)
            }, error = function(e) {
            warning("Failed to evaluate filter_expr ('", filter_expr, "') on ", sample_id, ": ", e$message)
            NULL
            })
            if (is.logical(keep_cells) && length(keep_cells) == ncol(seu)) {
            seu <- seu[, which(keep_cells)]
            message("Subsetting seu by filter_expr '", filter_expr, "' -> kept ", sum(keep_cells, na.rm = TRUE), " cells")
            } else if (is.numeric(keep_cells)) {
            seu <- seu[, keep_cells]
            message("Subsetting seu by numeric index from filter_expr, kept ", ncol(seu), " cells")
            } else {
            warning("filter_expr returned unexpected value; skipping subsetting")
            }
        }

		return(seu)
	}
