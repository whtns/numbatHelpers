# Roxygen headers for the exports that had no help page (docs-usability branch).
# Run once from the package root: python3 data-raw/roxy_spec.py [--check]
# Inserts a roxygen block directly above each function definition. If a bare
# "#' @export" block is already there, the title/params go above it and no second
# @export is added. Re-running is a no-op (functions that already carry a title
# are skipped).
import re, sys, glob

PHASES = 'Character vector of cell-cycle phase labels, in display order.'
COMMON = {
    'seu_path': 'Path to a Seurat object saved as `.rds` (typically `*_filtered_seu.rds`).',
    'seu_paths': 'Character vector (or list) of Seurat `.rds` paths; sample ids are parsed from the `SRR`/`SRX` accession in each path.',
    'seu': 'A Seurat object.',
    'cluster_order': 'Named list of cluster-order tables keyed by file name (as from [read_cluster_orders_table()]), or `NULL` to use the clusters as found.',
    'nb_paths': 'Character vector of numbat `.rds` paths; the one matching this sample\'s accession is used.',
    'numbat_rds_file': 'Path to one numbat result saved as `.rds` (`*_numbat.rds`).',
    'numbat_rds_files': 'Character vector of numbat `.rds` paths, one per sample.',
    'clone_simplifications': 'Named list (per sample) mapping numbat segment ids to SCNA labels, as from [compute_clone_simplifications()].',
    'large_clone_simplifications': 'Named list (per sample) mapping numbat segment ids to SCNA labels, as from [compute_clone_simplifications()].',
    'large_clone_comparisons': 'Named list (per sample) of clone comparisons such as `"2_v_1_1q+"`; the clones named in the comparison matching `scna_of_interest` are kept.',
    'group.by': 'Metadata column holding the cluster assignment.',
    'assay': 'Seurat assay to use.',
    'height': 'Plot height in inches.',
    'width': 'Plot width in inches.',
    'phase_levels': PHASES,
    'kept_phases': 'Phases to keep; `NULL` keeps all of `phase_levels`.',
    'scna_of_interest': 'SCNA (e.g. `"1q"`, `"16q"`) whose clone comparison is used.',
    'min_cells_per_cluster': 'Clusters with fewer cells are dropped.',
    'return_plots': 'If `TRUE`, return the plot objects instead of the output path.',
    'split_columns': 'Metadata column used to split heatmap columns.',
    'equalize_scna_clones': 'If `TRUE`, downsample so each SCNA clone has the same number of cells.',
    'sqlite_path': 'Path to the project SQLite database (`batch_hashes.sqlite`).',
    'label': 'Text inserted into the output file name.',
    'plot_path': 'Output file path for the plot.',
    'sample_id': 'Sample identifier (e.g. `"SRX10264523"`).',
    'tumor_id': 'Tumour accession (e.g. `"SRX10264523"`).',
    'file_id': 'File name of the Seurat object, used as the key in the cluster-orders table.',
    'kept_samples': 'Accessions to keep; `NULL` keeps all.',
    'numbat_dir': 'Directory holding numbat output.',
    'selected_samples': 'Accessions to include; `NULL` includes all.',
    'mygene': 'Gene to highlight.',
    'mygenes': 'Character vector of gene symbols.',
    'filepath': 'Path of the Seurat `.rds` file.',
    'hash': 'Cell-set hash (see [add_hash_metadata()]).',
    'clone_comparisons': 'Named list (per sample) of clone comparisons such as `"2_v_1_1q+"`.',
    'location': 'Which genes to test: `"cis"` (inside the SCNA), `"trans"` or `"all"`.',
    'hypoxia_expr': 'Optional R expression (string) evaluated in `seu@meta.data` to subset cells, e.g. `"hypoxia_score < 0.5"`.',
    'run_hypoxia_clustering': 'If `TRUE` (and `hypoxia_expr` is set), re-cluster after subsetting.',
    'cluster_resolutions': 'Clustering resolutions used when re-clustering.',
    'tmp_plot_path': 'If `TRUE`, write to a temporary file instead of `results/`.',
    'rb_scna_samples': 'Samples carrying the SCNA of interest.',
    'heatmap_groups': 'Metadata columns drawn as heatmap annotations.',
    'heatmap_arrangement': 'Metadata columns used to order heatmap columns.',
    'wo_nb': 'If `TRUE`, skip the numbat panels.',
    'resolutions': 'Clustering resolutions to compare.',
    'mylabel': 'Label used in titles and file names.',
    'fisher_p_val_threshold': 'Fisher test p-value threshold for marking clusters enriched in a clone.',
    '...': 'Passed on to the underlying function.',
    'gene_lists': 'Named list of gene-symbol vectors (one module score per element).',
    'marker_col': 'Name of the clustering whose markers are read from `seu@misc$markers`.',
    'col_arrangement': 'Metadata columns used to order heatmap columns.',
    'pvalueCutoff': 'Adjusted p-value cutoff.',
    'extension': 'Suffix added to output file names.',
    'slug': 'Short tag added to output file names.',
    'midline_threshold': 'Segments with more than this fraction of cells at posterior 0.3-0.7 are dropped.',
    'filter_midline': 'If `TRUE`, drop segments failing `midline_threshold`.',
    'suffix': 'Suffix added to output file names.',
    'mytitle': 'Plot title.',
    'var_y': 'Metadata column plotted on the y axis.',
}

FAM = {
    'io': 'numbat I/O', 'clones': 'clone labels and SCNA tables', 'heat': 'heatmaps and clone trees',
    'diffex': 'differential expression', 'enrich': 'enrichment', 'qc': 'Seurat QC and filtering',
    'cc': 'cell cycle and clusters', 'hyp': 'hypoxia', 'integ': 'integration',
    'paper': 'paper figures and tables', 'db': 'database helpers', 'util': 'pipeline utilities',
    'dep': 'deprecated',
}

# name: (family, title, description, return, {param: text})
S = {
 'add_hash_metadata': ('db', 'Hash a Seurat object\'s cells and record it in the project database',
   'Computes a digest of the cell barcodes, stores it in `seu$hash`, writes the object to `filepath` and records `(filepath, hash, n_cells)` in the `hashes` table.',
   'The path the object was saved to.',
   {'filepath': 'Path to save (or read) the object. If `NULL`, `output/seurat/<hash>_seu.rds`.', 'seu': 'A Seurat object; if `NULL` it is read from `filepath`.'}),
 'assemble_diploid_seu': ('integ', 'Build a cohort object of diploid cells',
   'Takes the diploid (numbat `GT_opt` empty) tumour cells from each filtered object, plus photoreceptor precursors if requested, and merges or integrates them. A sample that fails is skipped with a message rather than stopping the build.',
   'The path of the saved object (`out_path`).',
   {'filtered_seus_paths': 'Character vector or list of filtered Seurat `.rds` paths; `NA` entries are skipped.', 'out_path': 'Where to save the result.', 'integrate': 'If `TRUE`, integrate the samples; otherwise merge them.', 'include_pr_precursor': 'If `TRUE`, also keep photoreceptor-precursor cells.'}),
 'assign_phase_cluster_at_resolution': ('cc', 'Label clusters with cell-cycle phases at one resolution',
   'Reads a Seurat object and joins the per-cluster phase labels from `cluster_order` at the requested resolution.',
   'The Seurat object with phase labels added.',
   {'resolution': 'Index into the per-file cluster-order list (which resolution to use).'}),
 'calculate_clone_distribution': ('cc', 'Distribution of clones across clusters',
   'Tabulates and tests how each numbat clone is distributed over clusters, optionally restricted to the clones of one SCNA comparison.',
   'A table of clone counts per cluster, or the plots if `return_plots = TRUE`.',
   {'pairwise': 'If `TRUE`, test clones pairwise.'}),
 'collect_clusters_from_seus': ('cc', 'Collect cluster sizes from several Seurat objects',
   'Reads each object and counts cells per cluster at resolutions 0.2 to 1.0.',
   'A nested list: sample, then resolution, then a tibble of cluster sizes.',
   {'filtered_seus': 'Character vector of filtered Seurat `.rds` paths.'}),
 'compare_cluster_continuous_var': ('cc', 'Compare a continuous variable across clusters',
   'Plots a continuous metadata column or gene (e.g. a module score) across phase-labelled clusters and writes a PDF.',
   'The output PDF path.',
   {'continuous_var': 'Metadata column or gene to compare.'}),
 'compare_markers': ('cc', 'Compare marker expression across phase-labelled clusters',
   'Plots marker genes for each phase-labelled cluster and writes a PDF.', 'The output PDF path.', {}),
 'compile_subtype_violins': ('paper', 'Combine per-sample subtype violin plots',
   'Collates subtype-score violin plots into `results/all_subtype_scores.pdf`.', 'The output PDF path(s).',
   {'interesting_samples': 'Sample ids, in the same order as `subtype_violins`.', 'subtype_violins': 'List of per-sample violin plot lists.'}),
 'drop_bad_cells': ('qc', 'Remove unwanted cell types from a Seurat object',
   'Drops cells whose `type` is in `bad_cell_types` and saves the result next to the input as `*_dropped_cells_seu.rds`.',
   'The input `seu_path` (unchanged, for targets chaining).',
   {'bad_cell_types': 'Cell types (values of `seu$type`) to remove.'}),
 'dummy_cluster_order': ('cc', 'Make a placeholder cluster order',
   'Builds a cluster-order table in which every cluster gets a randomly drawn phase. Used when no curated order exists so that plotting can proceed.',
   'A list with one element `"0"`: a cluster-order tibble.',
   {'integrated': 'If `TRUE`, use the integrated clustering (`integrated_snn_res.0.4`).'}),
 'encode_cluster_order_to_hash_table': ('db', 'Store cluster orders in the project database',
   'Writes each cluster order as JSON into the `cluster_orders` table, replacing existing rows.',
   'Called for its side effect; returns `NULL` invisibly.',
   {'cluster_orders': 'Named list of cluster orders keyed by file name.'}),
 'enrichment_analysis': ('enrich', 'Gene-set enrichment of a differential-expression table',
   'Runs GSEA or ORA (clusterProfiler) on a differential-expression table.',
   'A clusterProfiler result object.',
   {'df': 'Differential-expression table with gene symbols as row names.', 'fold_change_col': 'Column holding the log fold change.', 'analysis_method': 'Either `"gsea"` or `"ora"`.', 'gene_set': 'MSigDB collection, e.g. `"H"` or `"C6"`.', 'TERM2GENE': 'Term-to-gene table used when `gene_set` is not `"C6"`.', 'annotate': 'If `TRUE`, add Entrez ids from `annotables::grch38`.'}),
 'filter_cluster_save_seu': ('qc', 'Add numbat clones to a Seurat object, filter, re-cluster and save',
   'Adds numbat `clone_opt`/`GT_opt` to the sample\'s unfiltered object, applies the filters, re-clusters and saves the filtered object. Returns `NA` if the sample has no unfiltered object or the numbat result lacks clone calls.',
   'The path of the filtered object, or `NA_character_`.',
   {'seus': 'Character vector of unfiltered Seurat `.rds` paths.', 'cluster_dictionary': 'Per-sample cluster dictionary (see [read_cluster_dictionary()]).', 'filter_expressions': 'Optional filter expressions applied to the metadata.', 'cells_to_remove': 'Per-sample cells to remove (see [read_cells_to_remove()]).', 'leiden_cluster_file': 'CSV with Leiden clusters from scanpy.'}),
 'filter_sample_qc': ('qc', 'Basic cell QC filter',
   'Keeps cells with `percent.mt < mito_threshold`, `nFeature_gene > nFeature_threshold` and `nCount_gene > nCount_threshold`.',
   'The filtered Seurat object.',
   {'mito_threshold': 'Maximum percent mitochondrial reads.', 'nCount_threshold': 'Minimum UMI count.', 'nFeature_threshold': 'Minimum number of genes detected.'}),
 'find_diffex_bw_clones_for_each_cluster_integrated': ('diffex', 'Clone differential expression within each cluster of an integrated object',
   'For each cluster of an integrated object, runs the clone comparisons in `clone_comparisons` against the numbat results of `kept_samples`.',
   'A nested list of differential-expression tables (cluster, then comparison).',
   {'clone_comparisons': 'Named list of comparisons, each a vector of segment ids.'}),
 'find_diffex_bw_divergent_clusters': ('diffex', 'Differential expression between two divergent clusters',
   'Runs [make_cluster_comparison()] for each clone comparison of the tumour whose clones are present in `seu`.',
   'A list of differential-expression results, one per comparison.',
   {'mynb': 'A numbat result object.', 'to_SCT_snn_res.': 'Clustering column holding `to_clust`.', 'to_clust': 'The two clusters to compare.'}),
 'generate_filtering_cell_counts': ('qc', 'Table of cell counts at each filtering step',
   'Combines the filter-inspection metadata with the filtered and low-hypoxia objects into one cell-count table per sample, written to `out_csv`.',
   'The path of the CSV.',
   {'filtered_seus': 'Filtered Seurat `.rds` paths.', 'seus_low_hypoxia': 'Low-hypoxia Seurat `.rds` paths.', 'filter_inspection_metadata': 'List of per-sample metadata frames from [extract_filter_metadata()].', 'out_csv': 'Output CSV path.'}),
 'heatmap_marker_genes': ('heat', 'Heatmap of cluster marker genes with subtype scores',
   'Scores the gene lists as modules, picks the top presto markers per cluster that are in `common_genes`, and draws a ComplexHeatmap.',
   'A ggplot (via ggplotify) of the heatmap.',
   {'common_genes': 'Data frame with a `Gene.Name` column (and optionally `mp`) of genes to consider.'}),
 'heatmap_marker_genes_debug': ('dep', 'Marker heatmap from explicit gene lists (deprecated)',
   'Draws the genes in `gene_lists` that are variable features as a ComplexHeatmap. Deprecated: use [heatmap_marker_genes()] or [seu_complex_heatmap()].',
   'A ggplot (via ggplotify) of the heatmap.', {}),
 'integration_by_scna_clones': ('integ', 'Integrate samples restricted to the clones of one SCNA',
   'Reads the objects, keeps the two clones of the `scna_of_interest` comparison in each (via [subset_seu_by_clones()]), integrates them with seuratTools and re-clusters.',
   'The path of the saved integrated object.', {}),
 'load_and_save_hypoxia_score': ('hyp', 'Score hypoxia and save',
   'Reads a Seurat object, adds cell-cycle scores if missing and a hypoxia module score, and saves it as `<prefix>_seu_hypoxia.rds`.',
   'The output path, or `NA_character_` for an `NA` input.', {}),
 'make_all_numbat_plots': ('io', 'Draw numbat\'s standard plots for one run',
   'For each iteration, writes the bulk-clone, bulk-subtree, expression and phylo-heatmap PNGs into `numbat_dir`.',
   'Called for its side effects (PNG files).',
   {'numbat_dir': 'One sample\'s numbat output directory.', 'num_iter': 'Number of numbat iterations to plot.', 'min_LLR': 'Minimum log-likelihood ratio for a segment to be shown.', 'genome': 'Genome build (`"hg38"` or `"hg19"`).', 'init_k': 'Initial number of clusters used in the run.', 'gtf': 'Gene annotation (numbat `gtf_hg38`).', 'overwrite': 'Overwrite existing plots.'}),
 'make_clone_distribution_figure': ('cc', 'Figure of clone distribution across clusters',
   'Draws heatmap, phase scatter and clone-distribution panels for one sample and writes a PDF.',
   'The output PDF path (or the plots if `return_plots = TRUE`).',
   {'group.bys': 'Clustering columns to draw.', 'file_id': 'Key for the cluster-orders table; defaults to the file name of `seu_path`.'}),
 'make_clustree_for_clone_comparison': ('cc', 'Clustree coloured by clone proportions for a clone pair',
   'Draws a clustree of the resolution sweep, restricted to the clones in `clone_set`, with nodes coloured by clone proportion.',
   'A clustree plot.',
   {'clone_set': 'SCNA labels (values of `seu$scna`) to keep.'}),
 'make_clustrees_for_sample': ('cc', 'Clustrees for every consecutive clone pair of a sample',
   'Runs [make_clustree_for_clone_comparison()] for each consecutive pair of SCNA clones.',
   'A list of clustree plots.', {}),
 'make_filepaths_unique_in_hashes_table': ('db', 'De-duplicate the hashes table',
   'Keeps one row per hash in the `hashes` table of `batch_hashes.sqlite` in the working directory.',
   'Called for its side effect.', {}),
 'make_integrated_collage': ('integ', 'Collage of heatmap, phase and clone panels for an integrated object',
   'Integrated-object version of the per-sample marker-heatmap collage.',
   'The output PDF path (or the plots if `return_plots = TRUE`).', {}),
 'make_rb_scna_ideograms': ('heat', 'Karyogram of numbat SCNAs for one tumour',
   'Draws the tumour\'s numbat segments (optionally dropping uncertain ones) on an hg38 karyogram and writes `results/karyograms/<id><suffix>_karyogram.pdf`.',
   'The output PDF path.', {'nb_path': 'Path to a numbat `.rds`.'}),
 'make_table_s09': ('paper', 'Supplementary table S9',
   'Alias of [make_table_s07()] (same layout).', 'See [make_table_s07()].', None),
 'make_table_s10': ('paper', 'Supplementary table S10',
   'Alias of [make_table_s07()] (same layout).', 'See [make_table_s07()].', None),
 'make_volcano_plots': ('diffex', 'Volcano plot of a clone comparison',
   'Draws an EnhancedVolcano plot of a differential-expression table, optionally coloured by chromosome.',
   'A ggplot.',
   {'myres': 'Differential-expression table with `chr`, `clone_comparison` and `diffex_comparison` columns, gene symbols as row names.', 'mysubtitle': 'Plot subtitle.', 'color_by_chrom': 'Colour points by chromosome.', 'force_genes': 'Genes always labelled.'}),
 'merge_hypoxia_with_diploid': ('hyp', 'Merge a low-hypoxia object with the diploid reference',
   'Converts both to v3 assays, removes shared cells from the diploid object, merges and saves.',
   'The output path.',
   {'hypoxia_seu_path': 'Path to the hypoxia-subset Seurat object.', 'diploid_seu_path': 'Path to the diploid reference object (see [assemble_diploid_seu()]).'}),
 'montage_images': ('paper', 'Tile images into one PDF',
   'Reads images with magick and writes a montage to `results/<numbat_dir>/<sample_id>_<label>.pdf`.',
   'The output PDF path.',
   {'plot_files': 'Image or PDF files to tile.', 'tile': 'magick tile geometry, e.g. `"6"` or `"4x"`.'}),
 'numeric_col_fun': ('heat', 'White-to-colour ramp for a numeric annotation',
   'Builds a `circlize::colorRamp2()` from white to `color` across the observed range of `myvec`. NAs are ignored and a constant column is widened so the ramp is valid.',
   'A colour-mapping function.',
   {'myvec': 'Numeric vector.', 'color': 'Colour at the top of the range.'}),
 'plot_cc': ('cc', 'Cell-cycle scatter coloured by cluster',
   'Plots S vs G2M scores per cell, coloured by `color.by`, optionally faceted by cluster.',
   'A ggplot or patchwork.',
   {'object': 'A Seurat object.', 'color.by': 'Metadata column for point colour.', 'faceted': 'Facet by cluster.', 'pt.size': 'Point size.'}),
 'plot_clone_cc_plots': ('cc', 'Cell-cycle distribution of clones',
   'Plots how the clones of the `scna_of_interest` comparison distribute over the levels of `var_y` (by default phase).',
   'A list of ggplots.',
   {'summary_function': '`"total"` or `"partial"` summary.', 'labeled_values': 'Levels of `var_y` to label.', 'var_y_levels': 'Order of `var_y` levels; defaults to the factor levels.'}),
 'plot_clone_pearls': ('cc', 'Pearl plot of clones across clusters', 'Draws the clone-by-cluster pearl plot for one sample.', 'A ggplot.', {}),
 'plot_feature_in_seu': ('qc', 'FeaturePlot of a sample with numbat clones',
   'Reads `output/seurat/<id>_seu.rds`, applies [filter_sample_qc()], adds the numbat clones and calls `Seurat::FeaturePlot()`.',
   'A ggplot.', {'...': 'Passed to `Seurat::FeaturePlot()` (e.g. `features`).'}),
 'plot_fig_01': ('paper', 'Figure 1', 'Draws manuscript Figure 1 (cell-cycle scatter panels).', 'The output PDF path.', {}),
 'plot_fig_02': ('paper', 'Figure 2',
   'Draws manuscript Figure 2: numbat phylo heatmap, clone tree and per-cluster panels.',
   'The output PDF path, or `NA_character_` for an `NA` input.',
   {'clone_labels_hash': 'Value of the `clone_labels_sqlite` target; only used to trigger rebuilds.', 'read_depth': 'If `TRUE`, add panels coloured by `nCount_gene` (written to `results/fig_02_t1e5_depth/`).'}),
 'plot_fig_04_05_panels': ('paper', 'Panels for figures 4 and 5', 'Draws the heatmap and phase-scatter panels used in Figures 4 and 5.', 'The output PDF path.', {}),
 'plot_fig_09_10': ('paper', 'Figures 9 and 10',
   'Recurrent-gene dot plots and enrichment comparison across corresponding clusters.',
   'The output PDF path.',
   {'seu_subset': 'Seurat paths to include.', 'corresponding_seus': 'All Seurat paths with corresponding clusters.', 'corresponding_clusters_diffex': 'Differential expression per corresponding cluster.', 'corresponding_clusters_enrichments': 'Enrichment per corresponding cluster.', 'widths': 'Page widths.', 'heights': 'Page heights.', 'common_seus': 'Objects used for the enrichment comparison; defaults to `seu_subset`.', '...': 'Passed to [dotplot_recurrent_genes()].'}),
 'plot_gene_clone_trend': ('diffex', 'Gene expression by cluster-clone group',
   'Jitter plot of each gene across the `cluster_clone` groups.', 'A ggplot.', {}),
 'plot_numbat': ('heat', 'numbat heatmap without the phylogeny',
   'Draws numbat\'s phylo heatmap (without the tree) with a clone annotation bar. The numbat object is copied first, so the caller\'s object is not modified.',
   'A ggplot/patchwork.',
   {'nb': 'A numbat result object (R6).', 'myseu': 'Seurat object of the same cells.', 'myannot': 'Cell annotation data frame with `cell` and `clone_opt`.', 'sort_by': 'Annotation column used to order cells.', 'show_segment_names_on_x': 'If `TRUE`, label segments under the heatmap.', '...': 'Passed to `nb$plot_phylo_heatmap()`.'}),
 'plot_numbat_w_phylo': ('heat', 'numbat heatmap with the phylogeny',
   'Like [plot_numbat()] but with the phylogeny shown.', 'A ggplot/patchwork.',
   {'nb': 'A numbat result object (R6).', 'myseu': 'Seurat object of the same cells.', 'myannot': 'Cell annotation data frame with `cell` and `clone_opt`.', 'show_segment_names_on_x': 'If `TRUE`, label segments under the heatmap.', '...': 'Passed to `nb$plot_phylo_heatmap()`.'}),
 'plot_phase_distribution_of_all_samples_by_scna': ('cc', 'Phase distribution by SCNA for several samples',
   'Plots the G1/S/G2M distribution per SCNA clone for each sample and combines them.', 'A patchwork.', {}),
 'plot_plae_celltype_expression': ('qc', 'Gene expression across retinal cell types (PLAE)',
   'Plots pseudobulk expression of the genes across PLAE retinal cell types, read from `data/plae_pseudobulk_counts.csv`.',
   'A ggplot.', {'plot_type': '`"box"` for box plots.'}),
 'plot_seu_clusters_and_markers': ('cc', 'Clusters and their marker genes', 'Draws the phase-labelled clusters and their markers for one sample.', 'The output PDF path.', {}),
 'plot_seu_marker_heatmap': ('heat', 'Per-sample marker-heatmap collage',
   'The main per-sample collage: marker heatmap with clone, phase and score annotations, clone UMAPs, stacked bars, optional clustree, segment tree and read-depth panels.',
   'The output PDF path, or `NA_character_` for an `NA` input.',
   {'display_cells': 'Optional cells to show.', 'bar_var': 'Variable for the stacked bars (`"clone"`).', 'bar_signif': 'Mark significant bars.', 'bar_signif_min_cells': 'Minimum cells for the significance test.', 'column_label_rot': 'Rotation of column labels.', 'segment_tree': 'Add the segment clone tree.', 'clustree': 'Add a clustree panel of the resolution sweep.', 'mark_removed_col': 'Metadata column marking cells removed by filtering.', 'score_annotations': 'Extra continuous metadata columns drawn as heatmap annotations.', 'read_depth': 'Add panels coloured by `nCount_gene`.', 'score_annotation_hues': 'Named colours for the score annotations.'}),
 'plot_seu_marker_heatmap_by_scna': ('heat', 'Marker-heatmap collage for the clones of one SCNA',
   'Like [plot_seu_marker_heatmap()] but restricted to the two clones of the `scna_of_interest` comparison.',
   'The output PDF path (or the plots if `return_plots = TRUE`).', {}),
 'plot_seu_marker_heatmap_by_scna_ara': ('heat', 'Marker-heatmap collage for the clones of one SCNA (alternate layout)',
   'Variant of [plot_seu_marker_heatmap_by_scna()] with a different panel layout.',
   'The output PDF path (or the plots if `return_plots = TRUE`).', {'column_split': 'Metadata column splitting heatmap columns.'}),
 'plot_seu_marker_heatmap_integrated': ('integ', 'Marker heatmap for an integrated object', 'Integrated-object version of [plot_seu_marker_heatmap()].', 'The output PDF path.', {}),
 'plot_study_cell_stats': ('qc', 'Per-study cell QC distributions',
   'Ridge plots of UMIs, genes and mitochondrial percentage per sample, coloured by study, with the QC thresholds marked.',
   'The output PDF path.',
   {'study_cell_stats': 'Per-cell table with `study`, `sample_id`, `nCount_gene`, `nFeature_gene` and `percent.mt`.', 'umi_threshold': 'UMI threshold line.', 'genes_threshold': 'Gene threshold line.', 'mito_threshold': 'Mitochondrial threshold line.', 'mito_expansion': 'Axis expansion for the mito panel.', 'bandwidth': 'Ridge bandwidth.', 'plot_height': 'Plot height; computed from the number of samples if `NULL`.', '...': 'Unused.'}),
 'plot_variability_at_SCNA': ('heat', 'Per-cell CNV posterior along each segment',
   'Plots each cell\'s CNV posterior (`p_cnv`) per segment, coloured by CNV state, with the clone as a tile strip.',
   'A ggplot.',
   {'phylo_plot_output': 'Per-cell, per-segment table (numbat `joint_post` joined with `clone_opt`).', 'chrom': 'Chromosome to show.', 'p_min': 'Posterior threshold line.'}),
 'read_batch_hashes': ('db', 'Batch hashes of a stored object', 'Looks up `filepath` in the `hashes` table, reads it and returns its unique `batch_hash` values.', 'A character vector, or `NULL` if `filepath` is `NULL`.', {}),
 'read_cells_to_remove': ('qc', 'Read the manual cell-exclusion workbook', 'Reads every sheet of an Excel workbook of cells to remove.', 'A named list of data frames, one per sheet.', {'cell_remove_file': 'Path to the `.xlsx` workbook.'}),
 'read_cluster_dictionary': ('cc', 'Read the cluster dictionary', 'Reads a tab-separated cluster dictionary and splits it by `sample_id`.', 'A named list of data frames, one per sample.', {'cluster_dictionary_path': 'Path to the dictionary (TSV despite the `.csv` default name).'}),
 'read_cluster_orders_table': ('db', 'Read stored cluster orders',
   'Reads the `cluster_orders` table, optionally for one file or one hash. Returns an empty list (or data frame) if the table does not exist.',
   'A named list of cluster orders (or a data frame if `as_list = FALSE`).',
   {'file_id': 'File name to look up.', 'hash': 'Cell-set hash to look up (via the `hashes` table).', 'as_list': 'Return a list of parsed orders rather than the raw table.'}),
 'read_seu_hash': ('db', 'Read rows of the hashes table', 'Returns the `hashes` rows for `filepath`, or all rows.', 'A data frame.', {}),
 'read_seu_path': ('db', 'Path of the object with a given hash', 'Looks up `hash` in the `hashes` table and returns the most recent file path.', 'A file path (character).', {}),
 'rename_target': ('util', 'Rename a target in a targets store',
   'Renames a target (including dynamic branches) in the store\'s object files and meta file, and optionally in `_targets.R`. Stops if the new name already exists.',
   'Invisibly, the renamed object file paths.',
   {'old_name': 'Current target name.', 'new_name': 'New target name.', 'store': 'Path to the targets store.', 'targets_file': 'Path to `_targets.R` to update, or `NULL` to skip.'}),
 'retrieve_numbat_rds_files': ('io', 'Find numbat result files',
   'Lists every `<accession>_numbat.rds` under `numbat_dir` (recursively), named by accession.',
   'A named character vector of paths (empty if none are found).', {}),
 'score_pca': ('cc', 'Distance between clones in PCA space', 'Averages PCA embeddings per clone and returns a correlation distance between clones.', 'A `dist` object.', {}),
 'send_pipeline_notification': ('util', 'Email a pipeline-finished notice',
   'Sends an email with blastula (if installed and `SMTP_*` variables are set) or `mail`. Does nothing if no recipient is set.',
   'Invisibly, `TRUE` if a message was sent, otherwise `FALSE`.',
   {'to': 'Recipient; defaults to `PIPELINE_NOTIFY_EMAIL`.', 'subject': 'Subject line.', 'body': 'Message body; a default with host and time if `NULL`.', 'from': 'Sender; defaults to `PIPELINE_NOTIFY_FROM`.'}),
 'seu_integrate_rbs': ('integ', 'Integrate several tumours\' numbat-annotated objects',
   'Reads the numbat-annotated object of each sample in `kept_samples`, integrates them with seuratTools and saves the result.',
   'The output path.', {'cluster_dictionary': 'Per-sample cluster dictionary (see [read_cluster_dictionary()]).'}),
 'simplify_gt': ('clones', 'Relabel numbat mutation-graph edges with SCNA names',
   'Replaces the segment ids on the edges of `mynb$mut_graph` with the chromosome names in `rb_scnas`.',
   'The modified numbat object.',
   {'mynb': 'A numbat result object.', 'rb_scnas': 'Named vector: chromosome name to SCNA label.'}),
 'simplify_gt_col': ('clones', 'Translate a numbat genotype string into SCNA labels',
   'Maps the comma-separated segment ids of one `GT_opt` value to SCNA labels using `scna_key`.',
   'A single string of SCNA labels (`""` for diploid).',
   {'gt_val': 'One `GT_opt` value, e.g. `"1a,16b"`.', 'scna_key': 'Data frame with columns `seg` and `scna`.'}),
 'subset_seu_by_clones': ('integ', 'Keep the two clones of an SCNA comparison',
   'Subsets `seu` to the two clones named in the `scna_of_interest` comparison of `sample_id` and optionally to cells passing `filter_expr`.',
   'The subset Seurat object.',
   {'filter_expr': 'Optional expression (string) evaluated in `seu@meta.data`.'}),
 'subset_seu_by_expression': ('hyp', 'Subset an object by a metadata expression and save',
   'Keeps cells for which `hypoxia_expr` is `TRUE`, optionally re-clusters, and saves the result with `slug` in the file name.',
   'The output path, or `NA_character_` for an `NA` input.',
   {'recompute_pca': 'Recompute PCA after subsetting.'}),
 'subset_to_1q': ('clones', 'Keep the 1q comparison clones of the cohort',
   'Keeps the hard-coded 1q comparison clones of each batch and labels cells `w_scna`/`wo_scna`, then assigns phase clusters.',
   'The subset Seurat object.', {'...': 'Passed to [assign_phase_clusters()].'}),
}


def split_args(sig):
    depth, cur, out, q, skip = 0, '', [], None, False
    for ch in sig:
        if skip:
            if ch == '\n': skip = False
            continue
        if not q and ch == '#':
            skip = True; continue
        if q:
            cur += ch
            if ch == q: q = None
            continue
        if ch in '"\'': q = ch
        elif ch in '([{': depth += 1
        elif ch in ')]}': depth -= 1
        if ch == ',' and depth == 0:
            out.append(cur); cur = ''
        else:
            cur += ch
    if cur.strip(): out.append(cur)
    names = []
    for a in out:
        a = re.sub(r'#[^\n]*', '', a).strip()
        if a: names.append(re.split(r'\s*=', a, 1)[0].strip().strip('`'))
    return names


def signature(text, start):
    i = text.index('function', start)
    i = text.index('(', i)
    depth, j, q = 0, i, None
    while True:
        ch = text[j]
        if q:
            if ch == q: q = None
        elif ch in '"\'': q = ch
        elif ch == '#':
            j = text.index('\n', j); continue
        elif ch == '(': depth += 1
        elif ch == ')':
            depth -= 1
            if depth == 0: return text[i + 1:j]
        j += 1


def wrap(prefix, text, width=96):
    words, lines, cur = text.split(), [], prefix
    for w in words:
        if len(cur) + len(w) + 1 > width and cur.strip() != prefix.strip():
            lines.append(cur.rstrip()); cur = "#'   "
        cur += w + ' '
    lines.append(cur.rstrip())
    return lines


check = '--check' in sys.argv or '--pass2' in sys.argv
files = {f: open(f).read() for f in sorted(glob.glob('R/*.R'))}
missing = []
for name, (fam, title, desc, ret, params) in S.items():
    pat = re.compile(r'^`?%s`?\s*(<-|=)\s*' % re.escape(name), re.M)
    for f, text in files.items():
        m = pat.search(text)
        if m: break
    else:
        print('NOT FOUND', name); continue
    before = text[:m.start()].split('\n')[:-1]
    # existing roxygen block directly above?
    k = len(before)
    while k > 0 and before[k - 1].startswith("#'"): k -= 1
    block = before[k:]
    if any(re.match(r"#'\s*[A-Za-z]", l) and not re.match(r"#'\s*@", l) for l in block):
        continue  # already titled
    lines = ["#' " + title, "#'"] + wrap("#' ", desc) + ["#'"]
    if params is None:
        lines.append("#' @inheritParams make_table_s07")
    else:
        rhs = text[m.end():]
        if rhs.startswith('function') or rhs.lstrip().startswith('function'):
            for a in split_args(signature(text, m.end())):
                d = params.get(a) or COMMON.get(a)
                if not d:
                    missing.append((name, a)); d = 'See Details.'
                lines += wrap("#' @param %s " % a, d)
    lines += wrap("#' @return ", ret)
    lines.append("#' @family %s" % FAM[fam])
    if not any('@export' in l for l in block):
        lines.append("#' @export")
    new = '\n'.join(before[:k] + lines + block) + '\n' + text[m.start():]
    files[f] = new
for n, a in missing: print('MISSING PARAM', n, a)
if not check:
    for f, t in files.items():
        if t != open(f).read(): open(f, 'w').write(t)


# ---- second pass: replace auto-generated placeholder titles ("Perform x operation",
# "Perform clustering analysis", "Add annotations to data") and "@return Function
# result" in existing blocks. name: (title, return)
T = {
 'split_by_cnv': ('Split cells by presence of one CNV segment', 'A list of two cell-barcode vectors: cells with the segment absent and present (posterior > 0.5).'),
 'annotate_cluster_membership': ('Flag genes of one diffex table that also appear in another', 'The first table with a logical column `new_col_name`.'),
 'tally_kooi_candidates': ('Read cis and trans clone-diffex workbooks for the Kooi candidate genes', 'A list with elements `cis` and `trans`.'),
 'retrieve_cell_stats': ('Per-cell QC values for one Seurat object', 'A data frame of `cell`, `nCount_gene`, `nFeature_gene`, `percent.mt` (from the database cache when present).'),
 'collect_study_metadata': ('Per-cell QC values for every study in the cohort', 'A data frame with one row per cell and a `study` column.'),
 'make_clone_comparison': ('Differential expression between two clones', 'A differential-expression table for the clone pair, restricted to genes in cis, trans or all.'),
 'make_clone_comparison_integrated': ('Differential expression between two clones of an integrated object', 'A differential-expression table for the clone pair.'),
 'compare_infercnv': ('Pick one sample from a list of Seurat objects (stub)', 'The Seurat object for `sample_id`.'),
 'retrieve_snakemake_params': ('Read numbat run parameters from its log', 'A list: the sample id and a named list of parameters.'),
 'retrieve_current_param': ('Extract one numbat parameter for every sample', 'A named list of parameter values, one per sample.'),
 'debranch_seus': ('Split filtered objects into per-branch objects', 'A character vector of per-branch Seurat `.rds` paths.'),
 'prep_seu_branch': ('Re-process a per-branch Seurat object', 'The re-normalised, re-clustered Seurat object.'),
 'split_seu_by_branch': ('Split one sample into per-branch objects', 'The path(s) of the per-branch objects (the input path if the sample has one branch).'),
 'make_table_s05': ('Supplementary table S5: clone percentages in the integrated objects', 'The output `.xlsx` path.'),
 'get_chr_arms': ('Chromosome-arm lengths from UCSC', 'A named numeric vector of arm lengths (bp) for autosomes, e.g. `1p`, `1q`. Needs internet access.'),
 'get_arms_ranges': ('hg38 chromosome-arm ranges from UCSC', 'A GRanges of chromosome arms (columns `chrom`, `arm`, `chrom_arm`). Needs internet access.'),
 'annotables_to_grange': ('GRCh38 gene annotation as GRanges', 'A GRanges built from `annotables::grch38`.'),
 'seu_factor_heatmap': ('Heatmap of factor (k-means/NMF) scores per cell', 'A ComplexHeatmap object.'),
 'annotate_cell_cycle_without_1q': ('Cell-cycle scoring without 1q genes', 'The Seurat object with S and G2M scores computed from cell-cycle genes outside 1q.'),
 'make_table_s03': ('Supplementary table S3: per-sample cluster summary', 'The output CSV path.'),
 'retrieve_genes_in_cis': ('Genes inside each numbat segment', 'A data frame of genes overlapping each consensus segment.'),
 'make_table_s08': ('Supplementary table S8: genes in each SCNA segment', 'The output CSV path.'),
 'binom_test_clone_percent': ('Binomial test of clone share per cluster', 'The table with test results added per cluster.'),
 'tabulate_clone_percent': ('Clone percentages per cluster with binomial tests', 'A data frame of clone percentages and p-values per cluster.'),
 'add_image_slide': ('Add a two-image slide to a PowerPoint', 'The updated `officer` presentation.'),
 'make_table_s01': ('Supplementary table S1: per-sample QC summary', 'The summary table (also written to `path`).'),
 'drop_y_axis': ('Remove y-axis titles and labels from a two-panel plot', 'The modified plot.'),
 'make_annoHighlight_from_consensus': ('Highlight one segment on a plotgardener ideogram', 'Called for its drawing side effect.'),
 'make_rb_scna_ideograms_multi': ('Karyograms of numbat SCNAs for several object versions', 'The output PDF paths.'),
 'make_rb_scna_ideograms_old': ('Karyogram from a consensus segment file (deprecated)', 'The output PDF path.'),
 'scale_x_reordered': ('x scale for `reorder_within()` labels', 'A ggplot2 scale.'),
 'scale_y_reordered': ('y scale for `reorder_within()` labels', 'A ggplot2 scale.'),
 'rb_scna_frequency_in_tcga_by_cancer_type': ('Frequency of RB SCNAs across TCGA cancer types', 'The output plot path (the table is written to `table_path`).'),
 'make_leng_sce': ('SingleCellExperiment from the Leng et al. FUCCI data', 'A SingleCellExperiment.'),
 'check_MYCN_mean_expression': ('MYCN expression summary for one sample', 'A one-row summary data frame.'),
 'table_cluster_markers': ('presto marker tables for resolutions 0.2-1.0', 'A named list of marker tables, one per resolution.'),
 'make_pdf_montages': ('Montage numbat plots and heatmaps per sample', 'The montage PDF paths.'),
 'make_expression_heatmap_comparison': ('Pair numbat expression plots with heatmaps in one PDF', 'The output PDF path.'),
 'collect_markers': ('Cluster markers for one sample', 'A marker table (or plotly table if `return_plotly = TRUE`).'),
 'collect_all_markers': ('Cluster markers for every sample, written to Excel', 'The output `.xlsx` path.'),
 'tabulate_clone_comparisons': ('Clone comparisons as a long table', 'A data frame with `sample_id`, `comparison` and `segment`.'),
 'remove_non_tumor_cells': ('Remove non-tumour cells (not implemented)', '`NULL`.'),
 'inspect_oncoprints': ('Combine cis, trans and all-gene comparison tables for inspection', 'A list of the three combined tables.'),
 'split_label_line': ('Break a comma-separated label over several lines', 'A single string with line breaks.'),
 'reference_plae_celltypes': ('Compare cluster expression with PLAE retinal cell types', 'A plot of the comparison.'),
 'wrap_scna_labels': ('Wrap SCNA labels for plotting', 'A character vector with line breaks.'),
 'run_speckle': ('speckle test of cluster proportions between clones', 'A list with the speckle `table` and `plot`.'),
 'run_speckle_for_set': ('speckle tests for several samples', 'Called for its side effects: `results/speckle/<group.by>.pdf` and `.xlsx`.'),
 'color_clustree_by_clone': ('Colour a clustree by one clone\'s share', 'A ggplot.'),
 'set_final_seus': ('Filtered objects of the selected samples', 'A named character vector of filtered Seurat paths.'),
 'run_velocity': ('RNA velocity of a per-branch object', 'An scvelo plot.'),
 'make_cluster_comparisons_by_phase_for_disctinct_clones': ('Cluster comparisons by phase for clones that differ', 'A list of differential-expression tables.'),
 'calc_silhouette': ('Silhouette widths of the clusterings of one object', 'The output PDF path.'),
 'find_genes_by_arm': ('Assign genes to chromosome arms', 'A data frame of genes with their chromosome arm.'),
 'find_cc_genes_by_arm': ('Assign cell-cycle genes to chromosome arms', 'A data frame of cell-cycle genes with their chromosome arm.'),
 'seu_complex_heatmap': ('ComplexHeatmap of a Seurat object', 'A ComplexHeatmap object.'),
 'seu_gene_heatmap': ('Marker-gene heatmap of a Seurat object', 'A ComplexHeatmap object.'),
 'seu_complex_heatmap2': ('ComplexHeatmap of a Seurat object (variant)', 'A ComplexHeatmap object.'),
 'interleave_lists': ('Interleave two lists', 'A list alternating elements of `list1` and `list2`.'),
 'assign_designated_phase_clusters': ('Label clusters with phases at the chosen resolution', 'The Seurat object with phase labels added.'),
 'calculate_arm_percent': ('Percent of each chromosome arm covered by segments', 'A data frame of arm coverage.'),
}


def pass2():
    files = {f: open(f).read().split('\n') for f in sorted(glob.glob('R/*.R'))}
    done = set()
    for f, L in files.items():
        for j, l in enumerate(L):
            m = re.match(r'^`?([A-Za-z0-9_.]+)`?\s*(<-|=)\s*function', l)
            if not m or m.group(1) not in T or m.group(1) in done: continue
            title, ret = T[m.group(1)]
            k = j
            while k > 0 and L[k - 1].startswith("#'"): k -= 1
            if k == j: continue
            for i in range(k, j):
                if re.match(r"#' (Perform .* operation|Perform clustering analysis|Add annotations to data|Use this if you need to clear old non-JSON data)\s*$", L[i]):
                    L[i] = "#' " + title
                if L[i].startswith("#' @return Function result"):
                    L[i] = "#' @return " + ret
            done.add(m.group(1))
    for f, L in files.items():
        t = '\n'.join(L)
        if t != open(f).read(): open(f, 'w').write(t)
    print('pass2 updated', len(done), 'of', len(T), sorted(set(T) - done))


if '--pass2' in sys.argv:
    pass2()
