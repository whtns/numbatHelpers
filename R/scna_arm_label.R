# Arm-level SCNA labels with a centromere-aware whole-chromosome rule (issue #64).
#
# The earlier rule called a segment whole-chromosome whenever it crossed the centromere by more than
# 5 Mb on each side, so a 1q gain starting a few Mb into 1p read "1+". Now a segment is
# whole-chromosome only when it covers >= whole_frac of BOTH arms; otherwise it takes the arm it
# covers more of (bp). Acrocentric chromosomes (13, 14, 15, 21, 22) have no p arm in the call set,
# so they are "q" unless the q arm is covered to whole_frac and the segment reaches the centromere.

# hg38 centromere midpoints and chromosome lengths (bp)
.SCNA_CEN <- c("1" = 123.5, "2" = 93.1, "3" = 92.2, "4" = 50.7, "5" = 48.3, "6" = 59.2, "7" = 59.8,
               "8" = 45.0, "9" = 44.4, "10" = 40.6, "11" = 52.7, "12" = 35.6, "13" = 17.0, "14" = 17.1,
               "15" = 18.4, "16" = 37.3, "17" = 24.9, "18" = 18.2, "19" = 25.9, "20" = 28.2,
               "21" = 11.9, "22" = 14.0) * 1e6
.SCNA_CHR_LEN <- c("1" = 248956422, "2" = 242193529, "3" = 198295559, "4" = 190214555, "5" = 181538259,
                   "6" = 170805979, "7" = 159345973, "8" = 145138636, "9" = 138394717, "10" = 133797422,
                   "11" = 135086622, "12" = 133275309, "13" = 114364328, "14" = 107043718,
                   "15" = 101991189, "16" = 90338345, "17" = 83257441, "18" = 80373285, "19" = 58617616,
                   "20" = 64444167, "21" = 46709983, "22" = 50818468)
.SCNA_ACRO <- c("13", "14", "15", "21", "22")

#' Arm of a CNV segment: "p", "q" or "" (whole chromosome)
#'
#' @param chrom Chromosome (1-22, with or without "chr")
#' @param seg_start,seg_end Segment coordinates (bp, hg38)
#' @param whole_frac Fraction of each arm a segment must cover to count as whole-chromosome
#' @return Character vector: "p", "q" or ""
#' @export
scna_arm <- function(chrom, seg_start, seg_end, whole_frac = 0.8) {
  chrom <- sub("^chr", "", as.character(chrom))
  cen <- unname(.SCNA_CEN[chrom]); len <- unname(.SCNA_CHR_LEN[chrom])
  p_cov <- pmax(0, pmin(seg_end, cen) - pmax(seg_start, 0)) / cen
  q_cov <- pmax(0, pmin(seg_end, len) - pmax(seg_start, cen)) / (len - cen)
  p_bp <- p_cov * cen; q_bp <- q_cov * (len - cen)
  acro <- chrom %in% .SCNA_ACRO
  out <- dplyr::case_when(
    is.na(cen) ~ NA_character_,
    acro & q_cov >= whole_frac & seg_start <= cen ~ "",
    acro ~ "q",
    p_cov >= whole_frac & q_cov >= whole_frac ~ "",
    p_bp >= q_bp ~ "p",
    TRUE ~ "q")
  # unknown chromosome (X, Y): midpoint rule cannot apply; leave no arm
  ifelse(is.na(out), "", out)
}

#' Arm-level label of a CNV segment ("1q+", "16q-", "7+", "6p cnLOH")
#'
#' @inheritParams scna_arm
#' @param cnv_state numbat cnv_state (amp, bamp, del, bdel, loh, ...)
#' @param minus Character used for losses ("-" or the Unicode minus)
#' @param loh_label Text for cnLOH (appended after the arm)
#' @param focal_bp Segments shorter than this get " (f)"; NA = never
#' @return Character vector of labels
#' @export
scna_arm_label <- function(chrom, seg_start, seg_end, cnv_state, whole_frac = 0.8, minus = "-",
                           loh_label = " cnLOH", focal_bp = NA) {
  chrom <- sub("^chr", "", as.character(chrom))
  arm <- scna_arm(chrom, seg_start, seg_end, whole_frac)
  state <- dplyr::case_when(cnv_state %in% c("amp", "bamp") ~ "+",
                            cnv_state %in% c("del", "bdel") ~ minus,
                            cnv_state == "loh" ~ loh_label,
                            TRUE ~ paste0(" ", cnv_state))
  focal <- if (is.na(focal_bp)) "" else ifelse(seg_end - seg_start < focal_bp, " (f)", "")
  paste0(chrom, arm, state, focal)
}
