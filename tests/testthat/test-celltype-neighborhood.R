# Neighborhood support for the celltype_m2 exclusion (2026-11-24).
# Two well-separated blobs in a 5-d embedding: a "rod" island (40 cells) and a tumor blob (60).
make_emb <- function() {
  set.seed(1)
  rod <- matrix(stats::rnorm(40 * 5, mean = 10), ncol = 5)
  tum <- matrix(stats::rnorm(60 * 5, mean = 0), ncol = 5)
  emb <- rbind(rod, tum)
  rownames(emb) <- paste0("cell", seq_len(nrow(emb)))
  emb
}

test_that("cells inside an excluded island get its group and a high share", {
  emb <- make_emb()
  seed <- c(rep("rod", 39), NA, rep(NA, 60))   # cell40 sits in the rod island, not a seed
  nb <- celltype_neighbor_support(emb, seed, k = 10)
  expect_equal(nb$group[40], "rod")
  expect_gte(nb$share[40], 0.9)
  expect_true(all(is.na(nb$group[41:100])))    # tumor blob has no seed neighbors
  expect_true(all(nb$share[41:100] == 0))
})

test_that("self is not counted as a neighbor", {
  emb <- make_emb()
  seed <- c("rod", rep(NA, 99))                  # a lone seed
  nb <- celltype_neighbor_support(emb, seed, k = 10)
  expect_lt(nb$share[1], 0.2)
})

test_that("no seeds gives NA groups", {
  nb <- celltype_neighbor_support(make_emb(), rep(NA_character_, 100), k = 10)
  expect_true(all(is.na(nb$group)))
  expect_true(all(is.na(nb$share)))
})
