test_that("deprecated functions warn and name their replacement", {
  withr::local_options(lifecycle_verbosity = "warning")
  expect_warning(
    tryCatch(pull_cluster_orders2(json_file = "no_such.json"),
             error = function(e) NULL),
    "pull_cluster_orders"
  )
})

test_that("deprecated functions stay exported", {
  dep <- c("diffex_groups_old", "heatmap_marker_genes_debug", "make_numbat_heatmaps_old",
           "make_rb_scna_ideograms_old", "plot_effect_of_filtering_old",
           "plot_effect_of_regression_old", "pull_cluster_orders2", "not_sure_what_this_does")
  expect_true(all(dep %in% getNamespaceExports("numbatHelpers")))
})
