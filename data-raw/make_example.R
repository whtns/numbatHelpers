# Builds the toy numbat output in inst/extdata/ used by examples, the vignette and the
# tests. Run from the package root: Rscript data-raw/make_example.R
#
# Source: numbat's own example data (TNBC1 from the numbat vignette), trimmed to 60
# cells. It is saved as a plain list with the fields this package reads from a numbat
# result (segs_consensus, joint_post, clone_post), not as a full numbat R6 object, so
# it stays small. Functions that need numbat's plotting methods (plot_clone_tree(),
# make_numbat_heatmaps()) need a real run.
#
# clone_post is made up for the example: 3 clones from the per-cell posteriors
#   clone 1: mean p_cnv < 0.5 over all segments (diploid, GT_opt "")
#   clones 2 and 3: the other cells, ranked by p_cnv on segment 16b (ties by barcode);
#   the top half is clone 3, which carries 16b, and the rest clone 2
suppressPackageStartupMessages({
  library(numbat)
  library(dplyr)
})

set.seed(1)
segs <- as.data.frame(numbat::segs_example)
jp <- as.data.frame(numbat::joint_post_example)

cells <- sort(sample(unique(jp$cell), 60))
jp <- jp[jp$cell %in% cells, c("cell", "CHROM", "seg", "seg_start", "seg_end", "cnv_state",
                               "p_cnv", "p_cnv_x", "p_cnv_y", "LLR")]
rownames(jp) <- NULL

per_cell <- jp |>
  group_by(cell) |>
  summarise(mean_p = mean(p_cnv, na.rm = TRUE),
            p16 = mean(p_cnv[seg == "16b"], na.rm = TRUE), .groups = "drop")
gt_all <- paste(unique(segs$seg[segs$cnv_state != "neu"]), collapse = ",")
gt_sub <- paste(setdiff(strsplit(gt_all, ",")[[1]], "16b"), collapse = ",")
clone_post <- per_cell |>
  mutate(aneu = mean_p >= 0.5,
         r16 = rank(ifelse(aneu, dplyr::coalesce(p16, 0), NA), ties.method = "first",
                    na.last = "keep"),
         clone_opt = dplyr::case_when(!aneu ~ 1L, r16 > sum(aneu) / 2 ~ 3L, TRUE ~ 2L),
         GT_opt = c("", gt_sub, gt_all)[clone_opt],
         p_cnv = mean_p) |>
  select(cell, clone_opt, GT_opt, p_cnv) |>
  as.data.frame()

nb <- list(segs_consensus = segs, joint_post = jp, clone_post = clone_post)

out <- file.path("inst", "extdata", "numbat", "SRX0000001")
dir.create(out, recursive = TRUE, showWarnings = FALSE)
saveRDS(nb, file.path(out, "SRX0000001_numbat.rds"), compress = "xz")
write.table(clone_post, file.path(out, "clone_post_2.tsv"), sep = "\t", quote = FALSE,
            row.names = FALSE)
message("clones: ", paste(names(table(clone_post$clone_opt)), table(clone_post$clone_opt),
                          sep = "=", collapse = " "))
message("size: ", file.size(file.path(out, "SRX0000001_numbat.rds")), " bytes")
