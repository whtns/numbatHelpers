# Package index

## numbat I/O

Find, read and plot numbat output.

- [`collate_iteration_summary()`](https://whtns.github.io/numbatHelpers/reference/collate_iteration_summary.md)
  : Collate one sample's numbat consensus rounds side by side
- [`convert_numbat_pngs()`](https://whtns.github.io/numbatHelpers/reference/convert_numbat_pngs.md)
  : Perform numbat-related analysis
- [`make_all_numbat_plots()`](https://whtns.github.io/numbatHelpers/reference/make_all_numbat_plots.md)
  : Draw numbat's standard plots for one run
- [`numbatHelpers_example()`](https://whtns.github.io/numbatHelpers/reference/numbatHelpers_example.md)
  : Paths to the bundled example numbat output
- [`numbat_complete_rounds()`](https://whtns.github.io/numbatHelpers/reference/numbat_complete_rounds.md)
  : Consensus rounds a numbat output directory can be loaded at
- [`numbat_match_round()`](https://whtns.github.io/numbatHelpers/reference/numbat_match_round.md)
  : Which consensus round on disk a numbat object's segmentation came
  from
- [`qc_numbat_rds()`](https://whtns.github.io/numbatHelpers/reference/qc_numbat_rds.md)
  : Inspect one rebuilt numbat RDS: summary row plus a diagnostic PDF
- [`retrieve_current_param()`](https://whtns.github.io/numbatHelpers/reference/retrieve_current_param.md)
  : Extract one numbat parameter for every sample
- [`retrieve_numbat_plot_type()`](https://whtns.github.io/numbatHelpers/reference/retrieve_numbat_plot_type.md)
  : Retrieve a specific plot type from a list of numbat plot paths
- [`retrieve_numbat_rds_files()`](https://whtns.github.io/numbatHelpers/reference/retrieve_numbat_rds_files.md)
  : Find numbat result files
- [`retrieve_numbat_seurat()`](https://whtns.github.io/numbatHelpers/reference/retrieve_numbat_seurat.md)
  : Title
- [`retrieve_segmentation()`](https://whtns.github.io/numbatHelpers/reference/retrieve_segmentation.md)
  : Read the per-cell segment posteriors of a numbat result
- [`retrieve_snakemake_params()`](https://whtns.github.io/numbatHelpers/reference/retrieve_snakemake_params.md)
  : Read numbat run parameters from its log

## Clone labels and SCNA tables

Name subclones by their copy-number changes and store the labels.

- [`add_scna_labels()`](https://whtns.github.io/numbatHelpers/reference/add_scna_labels.md)
  : Join stored subclone labels onto a Seurat object's cells

- [`annotate_cluster_scna_percentage()`](https://whtns.github.io/numbatHelpers/reference/annotate_cluster_scna_percentage.md)
  : Perform clustering analysis

- [`append_clone_nums()`](https://whtns.github.io/numbatHelpers/reference/append_clone_nums.md)
  : Append clone numbers to SCNA labels

- [`build_clone_labels()`](https://whtns.github.io/numbatHelpers/reference/build_clone_labels.md)
  : Build the subclone label table from numbat outputs and the clone
  simplifications

- [`calculate_6p_percent_affected()`](https://whtns.github.io/numbatHelpers/reference/calculate_6p_percent_affected.md)
  : Calculate or compute values

- [`calculate_arm_percent()`](https://whtns.github.io/numbatHelpers/reference/calculate_arm_percent.md)
  : Calculate or compute values

- [`clone_cc_plots_by_scna()`](https://whtns.github.io/numbatHelpers/reference/clone_cc_plots_by_scna.md)
  : Create a plot visualization

- [`clone_labels_db`](https://whtns.github.io/numbatHelpers/reference/clone_labels_db.md)
  : Subclone labels stored in batch_hashes.sqlite

- [`compute_clone_simplifications()`](https://whtns.github.io/numbatHelpers/reference/compute_clone_simplifications.md)
  : Compute clone simplifications from a numbat RDS file

- [`extract_full_segmentation()`](https://whtns.github.io/numbatHelpers/reference/extract_full_segmentation.md)
  : Extract or pull specific data elements

- [`filter_input_by_scna()`](https://whtns.github.io/numbatHelpers/reference/filter_input_by_scna.md)
  : Filter data based on specified criteria

- [`find_cc_genes_by_arm()`](https://whtns.github.io/numbatHelpers/reference/find_cc_genes_by_arm.md)
  : Assign cell-cycle genes to chromosome arms

- [`find_genes_by_arm()`](https://whtns.github.io/numbatHelpers/reference/find_genes_by_arm.md)
  : Assign genes to chromosome arms

- [`get_arms_ranges()`](https://whtns.github.io/numbatHelpers/reference/get_arms_ranges.md)
  : hg38 chromosome-arm ranges from UCSC

- [`get_chr_arms()`](https://whtns.github.io/numbatHelpers/reference/get_chr_arms.md)
  : Chromosome-arm lengths from UCSC

- [`make_rb_scna_ideograms_multi()`](https://whtns.github.io/numbatHelpers/reference/make_rb_scna_ideograms_multi.md)
  : Karyograms of numbat SCNAs for several object versions

- [`numbat_clone_geno_bulk()`](https://whtns.github.io/numbatHelpers/reference/numbat_clone_geno_bulk.md)
  : Colour a pseudobulk table by each clone's phylogeny genotype

- [`numbat_consensus_bulk()`](https://whtns.github.io/numbatHelpers/reference/numbat_consensus_bulk.md)
  : Colour a pseudobulk table by the consensus segment states

- [`numbat_rb_arm_frac()`](https://whtns.github.io/numbatHelpers/reference/numbat_rb_arm_frac.md)
  : Fraction of each canonical RB arm covered by a supporting call

- [`numbat_rb_events()`](https://whtns.github.io/numbatHelpers/reference/numbat_rb_events.md)
  : Canonical RB SCNAs present in a numbat consensus segmentation

- [`numbat_rb_segments()`](https://whtns.github.io/numbatHelpers/reference/numbat_rb_segments.md)
  : Segments supporting each canonical RB event

- [`numbat_related_clone_pairs()`](https://whtns.github.io/numbatHelpers/reference/numbat_related_clone_pairs.md)
  : Directly related clone pairs from numbat's clone tree

- [`numbat_scna_table()`](https://whtns.github.io/numbatHelpers/reference/numbat_scna_table.md)
  : Tidy the segments a numbat object called, with arms and cell
  fractions

- [`plot_enrichment_per_scna()`](https://whtns.github.io/numbatHelpers/reference/plot_enrichment_per_scna.md)
  : Create a plot visualization

- [`plot_numbat_scna_map()`](https://whtns.github.io/numbatHelpers/reference/plot_numbat_scna_map.md)
  : Per-chromosome SCNA map with arms, coordinates, states and cell
  fractions

- [`plot_numbat_scna_table()`](https://whtns.github.io/numbatHelpers/reference/plot_numbat_scna_table.md)
  : Render the SCNA table as a page-sized graphic

- [`plot_phase_distribution_by_scna()`](https://whtns.github.io/numbatHelpers/reference/plot_phase_distribution_by_scna.md)
  : Create a plot visualization

- [`plot_phase_wo_arm()`](https://whtns.github.io/numbatHelpers/reference/plot_phase_wo_arm.md)
  : Create a plot visualization

- [`plot_rb_scna_probability()`](https://whtns.github.io/numbatHelpers/reference/plot_rb_scna_probability.md)
  : Per-cell SCNA probability at the canonical RB events of one sample

- [`plot_scna_all_clone_res_collages()`](https://whtns.github.io/numbatHelpers/reference/plot_scna_all_clone_res_collages.md)
  : All-clone SCNA collages across a resolution sweep, hypoxia-removed
  cells marked

- [`plot_scna_two_clone_res_collages()`](https://whtns.github.io/numbatHelpers/reference/plot_scna_two_clone_res_collages.md)
  : Two-clone SCNA marker-heatmap collages across a resolution sweep

- [`plot_scna_violins()`](https://whtns.github.io/numbatHelpers/reference/plot_scna_violins.md)
  : Create a plot visualization

- [`pull_scna_segments()`](https://whtns.github.io/numbatHelpers/reference/pull_scna_segments.md)
  : Extract or pull specific data elements

- [`rb_scna_frequency_in_tcga_by_cancer_type()`](https://whtns.github.io/numbatHelpers/reference/rb_scna_frequency_in_tcga_by_cancer_type.md)
  : Frequency of RB SCNAs across TCGA cancer types

- [`read_clone_labels()`](https://whtns.github.io/numbatHelpers/reference/read_clone_labels.md)
  : Read stored subclone labels

- [`retrieve_genes_in_cis()`](https://whtns.github.io/numbatHelpers/reference/retrieve_genes_in_cis.md)
  : Genes inside each numbat segment

- [`s9_differing_segments()`](https://whtns.github.io/numbatHelpers/reference/s9_differing_segments.md)
  : Segments that differ between the two clones of an S9 pair, with
  arm-level labels

- [`sample_specific_analyses_of_tumors_with_scna_subclones_after_integration()`](https://whtns.github.io/numbatHelpers/reference/sample_specific_analyses_of_tumors_with_scna_subclones_after_integration.md)
  : Create a plot visualization

- [`scna_label_has()`](https://whtns.github.io/numbatHelpers/reference/scna_label_has.md)
  : Test subclone labels for an arm-level SCNA

- [`score_chrom_instability()`](https://whtns.github.io/numbatHelpers/reference/score_chrom_instability.md)
  : Score chromosomal instability using CIN gene signatures

- [`select_16q_clones()`](https://whtns.github.io/numbatHelpers/reference/select_16q_clones.md)
  : Subset a Seurat object to 16q clones

- [`select_1q_clones()`](https://whtns.github.io/numbatHelpers/reference/select_1q_clones.md)
  : Subset a Seurat object to 1q clones

- [`simplify_gt()`](https://whtns.github.io/numbatHelpers/reference/simplify_gt.md)
  : Relabel numbat mutation-graph edges with SCNA names

- [`simplify_gt_col()`](https://whtns.github.io/numbatHelpers/reference/simplify_gt_col.md)
  : Translate a numbat genotype string into SCNA labels

- [`split_by_cnv()`](https://whtns.github.io/numbatHelpers/reference/split_by_cnv.md)
  : Split cells by presence of one CNV segment

- [`subset_to_16q()`](https://whtns.github.io/numbatHelpers/reference/subset_to_16q.md)
  : Select 1q clone Seurat objects and save

- [`subset_to_1q()`](https://whtns.github.io/numbatHelpers/reference/subset_to_1q.md)
  : Keep the 1q comparison clones of the cohort

- [`wrap_scna_labels()`](https://whtns.github.io/numbatHelpers/reference/wrap_scna_labels.md)
  : Wrap SCNA labels for plotting

- [`write_clone_labels_db()`](https://whtns.github.io/numbatHelpers/reference/write_clone_labels_db.md)
  :

  Replace the stored labels for the samples in `labels`

## Heatmaps and clone trees

numbat heatmaps, clone trees, karyograms and marker heatmaps.

- [`color_clustree_by_clone()`](https://whtns.github.io/numbatHelpers/reference/color_clustree_by_clone.md)
  : Colour a clustree by one clone's share
- [`find_all_diffex_from_clustree()`](https://whtns.github.io/numbatHelpers/reference/find_all_diffex_from_clustree.md)
  : Perform differential expression analysis
- [`find_candidate_all_in_clustree_diffexes()`](https://whtns.github.io/numbatHelpers/reference/find_candidate_all_in_clustree_diffexes.md)
  : Perform differential expression analysis
- [`find_candidate_cis_in_clustree_diffexes()`](https://whtns.github.io/numbatHelpers/reference/find_candidate_cis_in_clustree_diffexes.md)
  : Perform differential expression analysis
- [`find_candidate_trans_in_clustree_diffexes()`](https://whtns.github.io/numbatHelpers/reference/find_candidate_trans_in_clustree_diffexes.md)
  : Perform differential expression analysis
- [`find_diffex_from_clustree()`](https://whtns.github.io/numbatHelpers/reference/find_diffex_from_clustree.md)
  : Perform differential expression analysis
- [`heatmap_from_cluster_diffex()`](https://whtns.github.io/numbatHelpers/reference/heatmap_from_cluster_diffex.md)
  : Perform differential expression analysis
- [`heatmap_marker_genes()`](https://whtns.github.io/numbatHelpers/reference/heatmap_marker_genes.md)
  : Heatmap of cluster marker genes with subtype scores
- [`make_annoHighlight_from_consensus()`](https://whtns.github.io/numbatHelpers/reference/make_annoHighlight_from_consensus.md)
  : Highlight one segment on a plotgardener ideogram
- [`make_expression_heatmap_comparison()`](https://whtns.github.io/numbatHelpers/reference/make_expression_heatmap_comparison.md)
  : Pair numbat expression plots with heatmaps in one PDF
- [`make_gistic_plot()`](https://whtns.github.io/numbatHelpers/reference/make_gistic_plot.md)
  : Create a plot visualization
- [`make_numbat_heatmaps()`](https://whtns.github.io/numbatHelpers/reference/make_numbat_heatmaps.md)
  : Make numbat heatmaps from Seurat and numbat objects
- [`make_numbat_plot_files()`](https://whtns.github.io/numbatHelpers/reference/make_numbat_plot_files.md)
  : Create a numbat-related plot visualization
- [`make_rb_scna_ideograms()`](https://whtns.github.io/numbatHelpers/reference/make_rb_scna_ideograms.md)
  : Karyogram of numbat SCNAs for one tumour
- [`numeric_col_fun()`](https://whtns.github.io/numbatHelpers/reference/numeric_col_fun.md)
  : White-to-colour ramp for a numeric annotation
- [`plot_clone_tree()`](https://whtns.github.io/numbatHelpers/reference/plot_clone_tree.md)
  : Plot numbat's clone tree for the cells of an object
- [`plot_clone_tree_from_path()`](https://whtns.github.io/numbatHelpers/reference/plot_clone_tree_from_path.md)
  : Create a plot visualization
- [`plot_clustree_per_comparison()`](https://whtns.github.io/numbatHelpers/reference/plot_clustree_per_comparison.md)
  : Create a plot visualization
- [`plot_corresponding_clusters_diffex_heatmaps()`](https://whtns.github.io/numbatHelpers/reference/plot_corresponding_clusters_diffex_heatmaps.md)
  : Create a heatmap visualization
- [`plot_hypoxia_gene_heatmap()`](https://whtns.github.io/numbatHelpers/reference/plot_hypoxia_gene_heatmap.md)
  : Calculate hypoxia score and add to Seurat metadata
- [`plot_merged_heatmap()`](https://whtns.github.io/numbatHelpers/reference/plot_merged_heatmap.md)
  : Create a heatmap visualization
- [`plot_numbat()`](https://whtns.github.io/numbatHelpers/reference/plot_numbat.md)
  : numbat heatmap without the phylogeny
- [`plot_numbat_bulk_clones()`](https://whtns.github.io/numbatHelpers/reference/plot_numbat_bulk_clones.md)
  : Render a numbat object's pseudobulk clone profiles at its selected
  round
- [`plot_numbat_w_phylo()`](https://whtns.github.io/numbatHelpers/reference/plot_numbat_w_phylo.md)
  : numbat heatmap with the phylogeny
- [`plot_seu_gene_heatmap()`](https://whtns.github.io/numbatHelpers/reference/plot_seu_gene_heatmap.md)
  : Create a heatmap visualization
- [`plot_seu_marker_heatmap()`](https://whtns.github.io/numbatHelpers/reference/plot_seu_marker_heatmap.md)
  : Per-sample marker-heatmap collage
- [`plot_seu_marker_heatmap_all_resolutions()`](https://whtns.github.io/numbatHelpers/reference/plot_seu_marker_heatmap_all_resolutions.md)
  : Create a heatmap visualization
- [`plot_seu_marker_heatmap_by_scna()`](https://whtns.github.io/numbatHelpers/reference/plot_seu_marker_heatmap_by_scna.md)
  : Marker-heatmap collage for the clones of one SCNA
- [`plot_seu_marker_heatmap_by_scna_ara()`](https://whtns.github.io/numbatHelpers/reference/plot_seu_marker_heatmap_by_scna_ara.md)
  : Marker-heatmap collage for the clones of one SCNA (alternate layout)
- [`plot_tcga_gistic()`](https://whtns.github.io/numbatHelpers/reference/plot_tcga_gistic.md)
  : Create a plot visualization
- [`plot_variability_at_SCNA()`](https://whtns.github.io/numbatHelpers/reference/plot_variability_at_SCNA.md)
  : Per-cell CNV posterior along each segment
- [`pull_clustree_tables()`](https://whtns.github.io/numbatHelpers/reference/pull_clustree_tables.md)
  : Extract or pull specific data elements
- [`save_clone_tree_from_path()`](https://whtns.github.io/numbatHelpers/reference/save_clone_tree_from_path.md)
  : Save the clone tree of one sample to PDF
- [`score_and_heatmap_seu()`](https://whtns.github.io/numbatHelpers/reference/score_and_heatmap_seu.md)
  : Calculate scores for the given data
- [`seu_complex_heatmap()`](https://whtns.github.io/numbatHelpers/reference/seu_complex_heatmap.md)
  : ComplexHeatmap of a Seurat object
- [`seu_complex_heatmap2()`](https://whtns.github.io/numbatHelpers/reference/seu_complex_heatmap2.md)
  : ComplexHeatmap of a Seurat object (variant)
- [`seu_factor_heatmap()`](https://whtns.github.io/numbatHelpers/reference/seu_factor_heatmap.md)
  : Heatmap of factor (k-means/NMF) scores per cell
- [`seu_gene_heatmap()`](https://whtns.github.io/numbatHelpers/reference/seu_gene_heatmap.md)
  : Marker-gene heatmap of a Seurat object

## Differential expression

Clone and cluster differential expression.

- [`clean_diffex()`](https://whtns.github.io/numbatHelpers/reference/clean_diffex.md)
  : Perform differential expression analysis
- [`clone_diff_per_cluster()`](https://whtns.github.io/numbatHelpers/reference/clone_diff_per_cluster.md)
  : Clone comparisons within one cluster of an integrated object
- [`compare_per_cluster_and_total_clone_diffex()`](https://whtns.github.io/numbatHelpers/reference/compare_per_cluster_and_total_clone_diffex.md)
  : Perform differential expression analysis
- [`convert_volcano_to_plotly()`](https://whtns.github.io/numbatHelpers/reference/convert_volcano_to_plotly.md)
  : Generate a volcano plot for differential expression data
- [`diffex_by_cluster()`](https://whtns.github.io/numbatHelpers/reference/diffex_by_cluster.md)
  : Perform differential expression analysis
- [`diffex_cells()`](https://whtns.github.io/numbatHelpers/reference/diffex_cells.md)
  : Perform differential expression analysis
- [`diffex_groups()`](https://whtns.github.io/numbatHelpers/reference/diffex_groups.md)
  : Perform differential expression analysis
- [`diffex_per_cluster()`](https://whtns.github.io/numbatHelpers/reference/diffex_per_cluster.md)
  : Perform differential expression analysis
- [`dotplot_diffex()`](https://whtns.github.io/numbatHelpers/reference/dotplot_diffex.md)
  : Create a plot visualization
- [`enrich_diffex_by_cluster()`](https://whtns.github.io/numbatHelpers/reference/enrich_diffex_by_cluster.md)
  : Perform differential expression analysis
- [`filter_oncoprint_diffex()`](https://whtns.github.io/numbatHelpers/reference/filter_oncoprint_diffex.md)
  : Filter data based on specified criteria
- [`find_diffex_bw_clones_for_each_cluster()`](https://whtns.github.io/numbatHelpers/reference/find_diffex_bw_clones_for_each_cluster.md)
  : Clone differential expression within each cluster of one sample
- [`find_diffex_bw_clones_for_each_cluster_integrated()`](https://whtns.github.io/numbatHelpers/reference/find_diffex_bw_clones_for_each_cluster_integrated.md)
  : Clone differential expression within each cluster of an integrated
  object
- [`find_diffex_bw_clusters_for_each_clone()`](https://whtns.github.io/numbatHelpers/reference/find_diffex_bw_clusters_for_each_clone.md)
  : Perform differential expression analysis
- [`find_diffex_bw_divergent_clusters()`](https://whtns.github.io/numbatHelpers/reference/find_diffex_bw_divergent_clusters.md)
  : Differential expression between two divergent clusters
- [`find_diffex_clone_vs_diploid()`](https://whtns.github.io/numbatHelpers/reference/find_diffex_clone_vs_diploid.md)
  : Differential expression of one tumor clone against the aggregated
  diploid object
- [`find_diffex_clones()`](https://whtns.github.io/numbatHelpers/reference/find_diffex_clones.md)
  : Differential expression between related clones of one sample
- [`find_diffex_clones_between_corresponding_states()`](https://whtns.github.io/numbatHelpers/reference/find_diffex_clones_between_corresponding_states.md)
  : Perform differential expression analysis
- [`find_diffex_clones_in_phase()`](https://whtns.github.io/numbatHelpers/reference/find_diffex_clones_in_phase.md)
  : Perform differential expression analysis
- [`find_diffex_clones_integrated()`](https://whtns.github.io/numbatHelpers/reference/find_diffex_clones_integrated.md)
  : Perform differential expression analysis
- [`find_diffex_clusters_between_corresponding_states()`](https://whtns.github.io/numbatHelpers/reference/find_diffex_clusters_between_corresponding_states.md)
  : Perform differential expression analysis
- [`gse_plot_from_clone_diffex()`](https://whtns.github.io/numbatHelpers/reference/gse_plot_from_clone_diffex.md)
  : Create a plot visualization
- [`gse_plot_from_cluster_diffex()`](https://whtns.github.io/numbatHelpers/reference/gse_plot_from_cluster_diffex.md)
  : Create a plot visualization
- [`make_clone_comparison()`](https://whtns.github.io/numbatHelpers/reference/make_clone_comparison.md)
  : Differential expression between two clones
- [`make_clone_comparison_integrated()`](https://whtns.github.io/numbatHelpers/reference/make_clone_comparison_integrated.md)
  : Differential expression between two clones of an integrated object
- [`make_cluster_comparison()`](https://whtns.github.io/numbatHelpers/reference/make_cluster_comparison.md)
  : Perform clustering analysis
- [`make_cluster_comparisons_by_phase_for_disctinct_clones()`](https://whtns.github.io/numbatHelpers/reference/make_cluster_comparisons_by_phase_for_disctinct_clones.md)
  : Cluster comparisons by phase for clones that differ
- [`make_oncoprint_diffex()`](https://whtns.github.io/numbatHelpers/reference/make_oncoprint_diffex.md)
  : Perform differential expression analysis
- [`make_oncoprint_diffex_unfiltered()`](https://whtns.github.io/numbatHelpers/reference/make_oncoprint_diffex_unfiltered.md)
  : Filter data based on specified criteria
- [`make_pairwise_plots()`](https://whtns.github.io/numbatHelpers/reference/make_pairwise_plots.md)
  : Create a plot visualization
- [`make_volcano_diffex_clones()`](https://whtns.github.io/numbatHelpers/reference/make_volcano_diffex_clones.md)
  : Perform differential expression analysis
- [`make_volcano_plots()`](https://whtns.github.io/numbatHelpers/reference/make_volcano_plots.md)
  : Volcano plot of a clone comparison
- [`plot_corresponding_clusters_diffex_volcanos()`](https://whtns.github.io/numbatHelpers/reference/plot_corresponding_clusters_diffex_volcanos.md)
  : Generate a volcano plot for differential expression data
- [`plot_diffex_genes_on_split_integrated_seu()`](https://whtns.github.io/numbatHelpers/reference/plot_diffex_genes_on_split_integrated_seu.md)
  : Create a plot visualization
- [`plot_gene_clone_trend()`](https://whtns.github.io/numbatHelpers/reference/plot_gene_clone_trend.md)
  : Gene expression by cluster-clone group
- [`plot_paper_clone_diffex()`](https://whtns.github.io/numbatHelpers/reference/plot_paper_clone_diffex.md)
  : Clone differential expression within each cell-state cluster (Fig.
  S13, S19, S24)
- [`plot_paper_cluster_diffex_of_interest()`](https://whtns.github.io/numbatHelpers/reference/plot_paper_cluster_diffex_of_interest.md)
  : Diffex and enrichment between chosen cell-state clusters (Fig. S20)
- [`plot_s9_cluster_diffex()`](https://whtns.github.io/numbatHelpers/reference/plot_s9_cluster_diffex.md)
  : Bubble pages and tables for the per-tumor within-cluster S9 diffex
- [`plot_several_diffex_clones_in_phase()`](https://whtns.github.io/numbatHelpers/reference/plot_several_diffex_clones_in_phase.md)
  : Title
- [`pull_cluster_comparisons()`](https://whtns.github.io/numbatHelpers/reference/pull_cluster_comparisons.md)
  : Perform clustering analysis
- [`s9_integrated_cluster_diffex()`](https://whtns.github.io/numbatHelpers/reference/s9_integrated_cluster_diffex.md)
  : With-vs-without diffex inside each cluster of an S9 integration
- [`s9_within_cluster_diffex()`](https://whtns.github.io/numbatHelpers/reference/s9_within_cluster_diffex.md)
  : Within-cluster diffex of every S9 pair of one tumor
- [`select_genes_from_arbitrary_diffex()`](https://whtns.github.io/numbatHelpers/reference/select_genes_from_arbitrary_diffex.md)
  : Perform differential expression analysis
- [`select_genes_to_plot()`](https://whtns.github.io/numbatHelpers/reference/select_genes_to_plot.md)
  : Create a plot visualization
- [`set_paper_cluster_comparisons()`](https://whtns.github.io/numbatHelpers/reference/set_paper_cluster_comparisons.md)
  [`read_paper_cluster_comparisons()`](https://whtns.github.io/numbatHelpers/reference/set_paper_cluster_comparisons.md)
  : Write / read the Fig. S20 cluster comparisons (table
  paper_cluster_comparisons)
- [`tabulate_clone_comparisons()`](https://whtns.github.io/numbatHelpers/reference/tabulate_clone_comparisons.md)
  : Clone comparisons as a long table
- [`tabulate_diffex_clones()`](https://whtns.github.io/numbatHelpers/reference/tabulate_diffex_clones.md)
  : Perform differential expression analysis
- [`tally_num_diffex()`](https://whtns.github.io/numbatHelpers/reference/tally_num_diffex.md)
  : Perform differential expression analysis
- [`volcano_plot_clone_clusters()`](https://whtns.github.io/numbatHelpers/reference/volcano_plot_clone_clusters.md)
  : Generate a volcano plot for differential expression data
- [`volcano_plot_clones()`](https://whtns.github.io/numbatHelpers/reference/volcano_plot_clones.md)
  : Generate a volcano plot for differential expression data

## Enrichment

Gene-set enrichment and recurrence across samples.

- [`compare_corresponding_enrichments()`](https://whtns.github.io/numbatHelpers/reference/compare_corresponding_enrichments.md)
  : Perform enrichment analysis
- [`compare_enrichment()`](https://whtns.github.io/numbatHelpers/reference/compare_enrichment.md)
  : Title
- [`compile_cis_trans_enrichment_recurrence()`](https://whtns.github.io/numbatHelpers/reference/compile_cis_trans_enrichment_recurrence.md)
  : Perform enrichment analysis
- [`compile_cis_trans_enrichment_recurrence_by_cluster()`](https://whtns.github.io/numbatHelpers/reference/compile_cis_trans_enrichment_recurrence_by_cluster.md)
  : Perform enrichment analysis
- [`dotplot_recurrent_genes()`](https://whtns.github.io/numbatHelpers/reference/dotplot_recurrent_genes.md)
  : Create a plot visualization
- [`enrich_by_cluster()`](https://whtns.github.io/numbatHelpers/reference/enrich_by_cluster.md)
  : Perform enrichment analysis
- [`enrich_oncoprints()`](https://whtns.github.io/numbatHelpers/reference/enrich_oncoprints.md)
  : Perform enrichment analysis
- [`enrich_oncoprints_clusters()`](https://whtns.github.io/numbatHelpers/reference/enrich_oncoprints_clusters.md)
  : Perform enrichment analysis
- [`enrichment_analysis()`](https://whtns.github.io/numbatHelpers/reference/enrichment_analysis.md)
  : Gene-set enrichment of a differential-expression table
- [`inspect_oncoprints()`](https://whtns.github.io/numbatHelpers/reference/inspect_oncoprints.md)
  : Combine cis, trans and all-gene comparison tables for inspection
- [`label_enrichment_by_cis()`](https://whtns.github.io/numbatHelpers/reference/label_enrichment_by_cis.md)
  : Perform enrichment analysis
- [`make_oncoprint_plots()`](https://whtns.github.io/numbatHelpers/reference/make_oncoprint_plots.md)
  : Create a plot visualization
- [`ora_analysis()`](https://whtns.github.io/numbatHelpers/reference/ora_analysis.md)
  : Over-representation analysis of a gene list
- [`ora_effect_of_regression()`](https://whtns.github.io/numbatHelpers/reference/ora_effect_of_regression.md)
  : Over-representation analysis of regression effects
- [`plot_corresponding_enrichment()`](https://whtns.github.io/numbatHelpers/reference/plot_corresponding_enrichment.md)
  : Create a plot visualization
- [`plot_enrichment()`](https://whtns.github.io/numbatHelpers/reference/plot_enrichment.md)
  : Dot plot of an enrichment result
- [`plot_enrichment_recurrence()`](https://whtns.github.io/numbatHelpers/reference/plot_enrichment_recurrence.md)
  : Create a plot visualization
- [`plot_enrichment_recurrence_by_cluster()`](https://whtns.github.io/numbatHelpers/reference/plot_enrichment_recurrence_by_cluster.md)
  : Create a plot visualization
- [`plot_recurrence()`](https://whtns.github.io/numbatHelpers/reference/plot_recurrence.md)
  : Create a plot visualization
- [`plot_venn_w_genes()`](https://whtns.github.io/numbatHelpers/reference/plot_venn_w_genes.md)
  : Create a plot visualization
- [`prep_for_enrichment()`](https://whtns.github.io/numbatHelpers/reference/prep_for_enrichment.md)
  : Perform enrichment analysis
- [`score_samples_for_celltype_enrichment()`](https://whtns.github.io/numbatHelpers/reference/score_samples_for_celltype_enrichment.md)
  : Calculate scores for the given data
- [`score_samples_for_rod_enrichment()`](https://whtns.github.io/numbatHelpers/reference/score_samples_for_rod_enrichment.md)
  : Calculate scores for the given data
- [`table_and_plot_enrichment()`](https://whtns.github.io/numbatHelpers/reference/table_and_plot_enrichment.md)
  : Create a plot visualization
- [`tally_kooi_candidates()`](https://whtns.github.io/numbatHelpers/reference/tally_kooi_candidates.md)
  : Read cis and trans clone-diffex workbooks for the Kooi candidate
  genes

## Pathway scoring

Pathway rankings, fgsea units and per-tumor meta-analysis for Fig. S9.

- [`pw_from_seurat()`](https://whtns.github.io/numbatHelpers/reference/pw_from_seurat.md)
  : Standardize a per-cell (Seurat FindMarkers) diffex table for pathway
  ranking

- [`pw_from_deseq()`](https://whtns.github.io/numbatHelpers/reference/pw_from_deseq.md)
  : Standardize a pseudobulk DESeq2 results table for pathway ranking

- [`pw_dosage_residual()`](https://whtns.github.io/numbatHelpers/reference/pw_dosage_residual.md)
  : Residual of y from its loess trend on x (deviation from the dosage
  trend)

- [`pw_rank()`](https://whtns.github.io/numbatHelpers/reference/pw_rank.md)
  : Gene ranking statistic of one unit

- [`pw_gene_sets()`](https://whtns.github.io/numbatHelpers/reference/pw_gene_sets.md)
  : MSigDB Hallmark plus Reactome gene sets

- [`pw_short_name()`](https://whtns.github.io/numbatHelpers/reference/pw_short_name.md)
  [`pw_collection()`](https://whtns.github.io/numbatHelpers/reference/pw_short_name.md)
  : Short pathway label and collection of an MSigDB set name

- [`pw_fgsea()`](https://whtns.github.io/numbatHelpers/reference/pw_fgsea.md)
  : fgsea on one ranking

- [`pw_gsea_units()`](https://whtns.github.io/numbatHelpers/reference/pw_gsea_units.md)
  : GSEA for every unit of a standardized diffex table

- [`pw_stouffer()`](https://whtns.github.io/numbatHelpers/reference/pw_stouffer.md)
  : Stouffer combination of unit z over clusters, per phase type and
  pooled

- [`pw_null_p()`](https://whtns.github.io/numbatHelpers/reference/pw_null_p.md)
  : Control null of meta Z: draws of the same number of control tumors

- [`pw_modules()`](https://whtns.github.io/numbatHelpers/reference/pw_modules.md)
  :

  Gene-set modules: sets overlapping at Jaccard \>= `jaccard` (average
  linkage)

- [`pw_unit_qc()`](https://whtns.github.io/numbatHelpers/reference/pw_unit_qc.md)
  : Per-unit clone differences in depth, percent.mt and G2M score

- [`pw_depth_link()`](https://whtns.github.io/numbatHelpers/reference/pw_depth_link.md)
  : Depth link of each pathway: Spearman of unit NES with the clones'
  depth ratio

- [`pw_meta()`](https://whtns.github.io/numbatHelpers/reference/pw_meta.md)
  : Meta-analysis of per-tumor pathway GSEA with a control null

## Cell types

Cell-type annotation and marker panels.

- [`annotate_celltype_m2()`](https://whtns.github.io/numbatHelpers/reference/annotate_celltype_m2.md)
  [`celltype_m2_calls()`](https://whtns.github.io/numbatHelpers/reference/annotate_celltype_m2.md)
  : Per-cell M2 cell-type call and cell-type exclusion

- [`browse_celltype_expression()`](https://whtns.github.io/numbatHelpers/reference/browse_celltype_expression.md)
  : Browse cell-type marker expression

- [`celltype_group()`](https://whtns.github.io/numbatHelpers/reference/celltype_group.md)
  : Harmonise cell-type names onto shared groups

- [`celltype_group_panels()`](https://whtns.github.io/numbatHelpers/reference/celltype_group_panels.md)
  : Which panels confirm each excluded group (any one suffices)

- [`celltype_m2_excluded_groups()`](https://whtns.github.io/numbatHelpers/reference/celltype_m2_excluded_groups.md)
  : Cell-type groups excluded at the filtering stage (decided
  2026-11-13, \#54)

- [`celltype_m2_palette()`](https://whtns.github.io/numbatHelpers/reference/celltype_m2_palette.md)
  : Fixed, high-contrast colours for the plae 30-type M2 calls

- [`celltype_marker_panels()`](https://whtns.github.io/numbatHelpers/reference/celltype_marker_panels.md)
  : Marker panels used to confirm an excluded call

- [`celltype_marker_support()`](https://whtns.github.io/numbatHelpers/reference/celltype_marker_support.md)
  : Calibrated marker-panel support

- [`celltype_meta_cols()`](https://whtns.github.io/numbatHelpers/reference/celltype_meta_cols.md)
  :

  Metadata columns written by
  [`annotate_celltype_m2()`](https://whtns.github.io/numbatHelpers/reference/annotate_celltype_m2.md)
  (refreshed on cached objects)

- [`celltype_neighbor_support()`](https://whtns.github.io/numbatHelpers/reference/celltype_neighbor_support.md)
  : Dominant excluded group among each cell's nearest neighbors

- [`celltype_panel_conditional()`](https://whtns.github.io/numbatHelpers/reference/celltype_panel_conditional.md)
  : Panel genes that count only together with another gene

- [`check_cluster_marker_gene()`](https://whtns.github.io/numbatHelpers/reference/check_cluster_marker_gene.md)
  : Perform clustering analysis

- [`composite_celltypes()`](https://whtns.github.io/numbatHelpers/reference/composite_celltypes.md)
  : Cell-type labels accepted into the composite diploid

- [`generate_plae_ref()`](https://whtns.github.io/numbatHelpers/reference/generate_plae_ref.md)
  : Build a PLAE reference for cell-type annotation

- [`plot_celltype_predictions()`](https://whtns.github.io/numbatHelpers/reference/plot_celltype_predictions.md)
  : Create a plot visualization

- [`plot_cluster_markers_by_cell_type()`](https://whtns.github.io/numbatHelpers/reference/plot_cluster_markers_by_cell_type.md)
  : Create a plot visualization

- [`reference_plae_celltypes()`](https://whtns.github.io/numbatHelpers/reference/reference_plae_celltypes.md)
  : Compare cluster expression with PLAE retinal cell types

- [`score_binary_celltype_clusters()`](https://whtns.github.io/numbatHelpers/reference/score_binary_celltype_clusters.md)
  : Calculate scores for the given data

- [`score_binary_celltype_markers()`](https://whtns.github.io/numbatHelpers/reference/score_binary_celltype_markers.md)
  : Calculate scores for the given data

## Hypoxia

Hypoxia scores and hypoxia-based subsets.

- [`add_hypoxia_score()`](https://whtns.github.io/numbatHelpers/reference/add_hypoxia_score.md)
  : Subset Seurat object to high-hypoxia cells and save
- [`assess_hypoxia_clustering_grid()`](https://whtns.github.io/numbatHelpers/reference/assess_hypoxia_clustering_grid.md)
  : Assess hypoxia threshold x clustering resolution for one sample.
- [`collate_hypoxia_summary()`](https://whtns.github.io/numbatHelpers/reference/collate_hypoxia_summary.md)
  : Collate per-sample hypoxia partition summary
- [`identify_hypoxia_clusters()`](https://whtns.github.io/numbatHelpers/reference/identify_hypoxia_clusters.md)
  : Identify outlier-hypoxia clusters at one grouping
- [`load_and_save_hypoxia_score()`](https://whtns.github.io/numbatHelpers/reference/load_and_save_hypoxia_score.md)
  : Score hypoxia and save
- [`merge_hypoxia_with_diploid()`](https://whtns.github.io/numbatHelpers/reference/merge_hypoxia_with_diploid.md)
  : Merge a low-hypoxia object with the diploid reference
- [`pick_hypoxia_anchor()`](https://whtns.github.io/numbatHelpers/reference/pick_hypoxia_anchor.md)
  : Pick the anchor (lowest stable) resolution from a sweep's
  flagged-cell counts
- [`plot_hypoxia_low_res_collages()`](https://whtns.github.io/numbatHelpers/reference/plot_hypoxia_low_res_collages.md)
  : Two-resolution marker-heatmap collages for a low-hypoxia object
- [`plot_hypoxia_mito_score_boxplots()`](https://whtns.github.io/numbatHelpers/reference/plot_hypoxia_mito_score_boxplots.md)
  : Boxplot of per-cluster hypoxia and mitochondrial score by resolution
- [`plot_hypoxia_score()`](https://whtns.github.io/numbatHelpers/reference/plot_hypoxia_score.md)
  : Plot hypoxia score for a Seurat object
- [`plot_integrated_1q_fig_low_hypoxia()`](https://whtns.github.io/numbatHelpers/reference/plot_integrated_1q_fig_low_hypoxia.md)
  : Create a plot visualization
- [`read_all_hypoxia_scores()`](https://whtns.github.io/numbatHelpers/reference/read_all_hypoxia_scores.md)
  : Read all hypoxia Seurat RDS files and pull hypoxia_score metadata
- [`split_hypoxia_by_clusters()`](https://whtns.github.io/numbatHelpers/reference/split_hypoxia_by_clusters.md)
  : Split a hypoxia-scored Seurat object into low/high subsets by
  clustering
- [`subset_seu_by_expression()`](https://whtns.github.io/numbatHelpers/reference/subset_seu_by_expression.md)
  : Subset an object by a metadata expression and save
- [`subset_to_high_hypoxia()`](https://whtns.github.io/numbatHelpers/reference/subset_to_high_hypoxia.md)
  : Subset Seurat object to low-hypoxia cells and save
- [`subset_to_low_hypoxia()`](https://whtns.github.io/numbatHelpers/reference/subset_to_low_hypoxia.md)
  : Compute and save hypoxia score for a Seurat RDS file

## Integration

Integrating samples, diploid references and S9 clone pairs.

- [`annotate_integrated_states()`](https://whtns.github.io/numbatHelpers/reference/annotate_integrated_states.md)
  : Label the clusters of a paper integration with cell states
- [`assemble_diploid_seu()`](https://whtns.github.io/numbatHelpers/reference/assemble_diploid_seu.md)
  : Build a cohort object of diploid cells
- [`check_integrated_cluster_numbers()`](https://whtns.github.io/numbatHelpers/reference/check_integrated_cluster_numbers.md)
  : Select 16q clone Seurat objects and save
- [`convert_seu_to_scanpy()`](https://whtns.github.io/numbatHelpers/reference/convert_seu_to_scanpy.md)
  : Convert data from one format to another
- [`convert_v5_to_v3()`](https://whtns.github.io/numbatHelpers/reference/convert_v5_to_v3.md)
  : Convert data from one format to another
- [`integrate_s9_group()`](https://whtns.github.io/numbatHelpers/reference/integrate_s9_group.md)
  : Integrate the S9 clone pairs of one group
- [`integration_by_scna_clones()`](https://whtns.github.io/numbatHelpers/reference/integration_by_scna_clones.md)
  : Integrate samples restricted to the clones of one SCNA
- [`make_integrated_collage()`](https://whtns.github.io/numbatHelpers/reference/make_integrated_collage.md)
  : Collage of heatmap, phase and clone panels for an integrated object
- [`make_integrated_numbat_plots()`](https://whtns.github.io/numbatHelpers/reference/make_integrated_numbat_plots.md)
  : Make integrated numbat plots
- [`make_s9_integration_groups()`](https://whtns.github.io/numbatHelpers/reference/make_s9_integration_groups.md)
  : Integration groups of S9 pairs
- [`paper_integrated_path()`](https://whtns.github.io/numbatHelpers/reference/paper_integrated_path.md)
  [`paper_sample_paths()`](https://whtns.github.io/numbatHelpers/reference/paper_integrated_path.md)
  : Pick the integrated object / the per-sample objects from
  annotate_integrated_states() output
- [`plot_diploid_seu_umaps()`](https://whtns.github.io/numbatHelpers/reference/plot_diploid_seu_umaps.md)
  : Plot UMAP and feature plots for a diploid Seurat object and save to
  PDF
- [`plot_integrated_1q_fig()`](https://whtns.github.io/numbatHelpers/reference/plot_integrated_1q_fig.md)
  : Create a plot visualization
- [`plot_integrated_resolutions()`](https://whtns.github.io/numbatHelpers/reference/plot_integrated_resolutions.md)
  : Integrated clusters at alternative resolutions (Fig. S10-S12)
- [`plot_paper_integration_fig()`](https://whtns.github.io/numbatHelpers/reference/plot_paper_integration_fig.md)
  : Integration overview figure (Fig. 4, Fig. 5, Fig. S21)
- [`plot_s9_integrations()`](https://whtns.github.io/numbatHelpers/reference/plot_s9_integrations.md)
  : Pages and tables for the S9 clone-pair integrations
- [`plot_seu_marker_heatmap_integrated()`](https://whtns.github.io/numbatHelpers/reference/plot_seu_marker_heatmap_integrated.md)
  : Marker heatmap for an integrated object
- [`read_s9_pairs()`](https://whtns.github.io/numbatHelpers/reference/read_s9_pairs.md)
  : Read the Fig. S9 clone pairs
- [`s9_cell_groups()`](https://whtns.github.io/numbatHelpers/reference/s9_cell_groups.md)
  : Assign cells to the two clones of an S9 pair
- [`s9_input_paths()`](https://whtns.github.io/numbatHelpers/reference/s9_input_paths.md)
  : Input files of the S9 pairs (for file tracking)
- [`s9_locate_genes()`](https://whtns.github.io/numbatHelpers/reference/s9_locate_genes.md)
  : Locate genes relative to an S9 pair's differing segments
- [`s9_slug()`](https://whtns.github.io/numbatHelpers/reference/s9_slug.md)
  : File-name slug of an S9 page title (same as the S9 builder, so names
  line up)
- [`seu_integrate_rbs()`](https://whtns.github.io/numbatHelpers/reference/seu_integrate_rbs.md)
  : Integrate several tumours' numbat-annotated objects
- [`subset_seu_by_clones()`](https://whtns.github.io/numbatHelpers/reference/subset_seu_by_clones.md)
  : Keep the two clones of an SCNA comparison
- [`tabulate_clone_percent_integrated()`](https://whtns.github.io/numbatHelpers/reference/tabulate_clone_percent_integrated.md)
  : Clone percentages per cluster in an integrated object

## Seurat QC and filtering

Cell QC, read depth and filtering.

- [`add_depth_annot()`](https://whtns.github.io/numbatHelpers/reference/add_depth_annot.md)
  : Attach a depth bin column to a numbat annotation frame

- [`add_phase_to_filtered_seu()`](https://whtns.github.io/numbatHelpers/reference/add_phase_to_filtered_seu.md)
  : Add cell cycle Phase to a filtered Seurat object and save

- [`annotate_filter_reason()`](https://whtns.github.io/numbatHelpers/reference/annotate_filter_reason.md)
  : Filter data based on specified criteria

- [`apply_filter_criteria()`](https://whtns.github.io/numbatHelpers/reference/apply_filter_criteria.md)
  : Simulate filtering pipeline on per-cell metadata and return staged
  cell counts

- [`bulk_extract_seu_metadata()`](https://whtns.github.io/numbatHelpers/reference/bulk_extract_seu_metadata.md)
  : Bulk-extract metadata from a named character vector of filepaths

- [`check_MYCN_mean_expression()`](https://whtns.github.io/numbatHelpers/reference/check_MYCN_mean_expression.md)
  : MYCN expression summary for one sample

- [`check_merged_metadata()`](https://whtns.github.io/numbatHelpers/reference/check_merged_metadata.md)
  : Merge or join datasets

- [`clone_depth_pal()`](https://whtns.github.io/numbatHelpers/reference/clone_depth_pal.md)
  : Combined palette for a clone bar plus a depth bar

- [`collect_study_metadata()`](https://whtns.github.io/numbatHelpers/reference/collect_study_metadata.md)
  : Per-cell QC values for every study in the cohort

- [`depth_bin_pal()`](https://whtns.github.io/numbatHelpers/reference/depth_bin_pal.md)
  :

  Palette for
  [`depth_bins()`](https://whtns.github.io/numbatHelpers/reference/depth_bins.md)

- [`depth_bins()`](https://whtns.github.io/numbatHelpers/reference/depth_bins.md)
  : Bin per-cell counts into fixed, cross-sample-comparable depth
  classes

- [`drop_bad_cells()`](https://whtns.github.io/numbatHelpers/reference/drop_bad_cells.md)
  : Remove unwanted cell types from a Seurat object

- [`drop_cluster_orders_table()`](https://whtns.github.io/numbatHelpers/reference/drop_cluster_orders_table.md)
  : Drop and recreate cluster_orders table Use this if you need to clear
  old non-JSON data

- [`drop_mt_cluster()`](https://whtns.github.io/numbatHelpers/reference/drop_mt_cluster.md)
  : Perform clustering analysis

- [`drop_y_axis()`](https://whtns.github.io/numbatHelpers/reference/drop_y_axis.md)
  : Remove y-axis titles and labels from a two-panel plot

- [`extract_filter_metadata()`](https://whtns.github.io/numbatHelpers/reference/extract_filter_metadata.md)
  : Extract per-cell filtering metadata from an unfiltered Seurat RDS

- [`extract_seu_metadata()`](https://whtns.github.io/numbatHelpers/reference/extract_seu_metadata.md)
  : Extract metadata from a Seurat object and write to SQLite

- [`filter_cluster_save_seu()`](https://whtns.github.io/numbatHelpers/reference/filter_cluster_save_seu.md)
  : Add numbat clones to a Seurat object, filter, re-cluster and save

- [`filter_input_by_region()`](https://whtns.github.io/numbatHelpers/reference/filter_input_by_region.md)
  : Filter data based on specified criteria

- [`filter_numbat_cells()`](https://whtns.github.io/numbatHelpers/reference/filter_numbat_cells.md)
  : Filter data based on specified criteria

- [`filter_phylo_plot()`](https://whtns.github.io/numbatHelpers/reference/filter_phylo_plot.md)
  : Create a plot visualization

- [`filter_sample_qc()`](https://whtns.github.io/numbatHelpers/reference/filter_sample_qc.md)
  : Basic cell QC filter

- [`generate_filtering_cell_counts()`](https://whtns.github.io/numbatHelpers/reference/generate_filtering_cell_counts.md)
  : Table of cell counts at each filtering step

- [`get_cell_qc_values()`](https://whtns.github.io/numbatHelpers/reference/get_cell_qc_values.md)
  : Retrieve per-cell QC values for one Seurat object

- [`get_merged_metadata()`](https://whtns.github.io/numbatHelpers/reference/get_merged_metadata.md)
  : Merge or join datasets

- [`get_metadata_summary()`](https://whtns.github.io/numbatHelpers/reference/get_metadata_summary.md)
  : Summarise metadata columns for one Seurat object

- [`get_qc_metrics()`](https://whtns.github.io/numbatHelpers/reference/get_qc_metrics.md)
  : Retrieve QC metric summaries for one or all objects

- [`get_sample_cell_depth()`](https://whtns.github.io/numbatHelpers/reference/get_sample_cell_depth.md)
  : Per-cell sequencing depth for one sample, from the QC database

- [`make_filtered_numbat_plots()`](https://whtns.github.io/numbatHelpers/reference/make_filtered_numbat_plots.md)
  : Create a numbat-related plot visualization

- [`make_sample_exclusion_table()`](https://whtns.github.io/numbatHelpers/reference/make_sample_exclusion_table.md)
  : Build per-sample exclusion and SCNA-suitability table

- [`parse_metadata_summary()`](https://whtns.github.io/numbatHelpers/reference/parse_metadata_summary.md)
  : Parse a JSON summary column from get_metadata_summary() into a named
  list

- [`plot_cell_depth_panel()`](https://whtns.github.io/numbatHelpers/reference/plot_cell_depth_panel.md)
  : Draw the per-sample sequencing-depth panel

- [`plot_effect_of_filtering()`](https://whtns.github.io/numbatHelpers/reference/plot_effect_of_filtering.md)
  : Create a plot visualization

- [`plot_effect_of_regression()`](https://whtns.github.io/numbatHelpers/reference/plot_effect_of_regression.md)
  : Create a plot visualization

- [`plot_feature_across_seus()`](https://whtns.github.io/numbatHelpers/reference/plot_feature_across_seus.md)
  : Generate a feature plot

- [`plot_feature_in_seu()`](https://whtns.github.io/numbatHelpers/reference/plot_feature_in_seu.md)
  : FeaturePlot of a sample with numbat clones

- [`plot_filter_sweep()`](https://whtns.github.io/numbatHelpers/reference/plot_filter_sweep.md)
  : Sweep QC threshold combinations and plot cell survival landscape

- [`plot_filtering_impact()`](https://whtns.github.io/numbatHelpers/reference/plot_filtering_impact.md)
  : Cohort summary of what each filter removes, by numbat genotype
  (issue \#54)

- [`plot_filtering_steps()`](https://whtns.github.io/numbatHelpers/reference/plot_filtering_steps.md)
  : Per-sample filtering steps: cells remaining after each filter, by
  numbat genotype (#54)

- [`plot_filtering_timeline()`](https://whtns.github.io/numbatHelpers/reference/plot_filtering_timeline.md)
  : Create a plot visualization

- [`plot_plae_celltype_expression()`](https://whtns.github.io/numbatHelpers/reference/plot_plae_celltype_expression.md)
  : Gene expression across retinal cell types (PLAE)

- [`plot_study_cell_stats()`](https://whtns.github.io/numbatHelpers/reference/plot_study_cell_stats.md)
  : Per-study cell QC distributions

- [`plot_study_metadata()`](https://whtns.github.io/numbatHelpers/reference/plot_study_metadata.md)
  : Create a plot visualization

- [`prep_unfiltered_seu()`](https://whtns.github.io/numbatHelpers/reference/prep_unfiltered_seu.md)
  : Filter data based on specified criteria

- [`read_cells_to_remove()`](https://whtns.github.io/numbatHelpers/reference/read_cells_to_remove.md)
  : Read the manual cell-exclusion workbook

- [`regress_filtered_seu()`](https://whtns.github.io/numbatHelpers/reference/regress_filtered_seu.md)
  : Filter data based on specified criteria

- [`remove_non_tumor_cells()`](https://whtns.github.io/numbatHelpers/reference/remove_non_tumor_cells.md)
  : Remove non-tumour cells (not implemented)

- [`retrieve_cell_stats()`](https://whtns.github.io/numbatHelpers/reference/retrieve_cell_stats.md)
  : Per-cell QC values for one Seurat object

- [`score_filtration()`](https://whtns.github.io/numbatHelpers/reference/score_filtration.md)
  : Calculate scores for the given data

## Cell cycle and clusters

Cell-cycle phases, cluster orders and cluster composition.

- [`annotate_cell_cycle_singleR()`](https://whtns.github.io/numbatHelpers/reference/annotate_cell_cycle_singleR.md)
  : Add annotations to data
- [`annotate_cell_cycle_without_1q()`](https://whtns.github.io/numbatHelpers/reference/annotate_cell_cycle_without_1q.md)
  : Cell-cycle scoring without 1q genes
- [`annotate_cluster_membership()`](https://whtns.github.io/numbatHelpers/reference/annotate_cluster_membership.md)
  : Flag genes of one diffex table that also appear in another
- [`annotate_seu_with_rb_subtype_gene_expression()`](https://whtns.github.io/numbatHelpers/reference/annotate_seu_with_rb_subtype_gene_expression.md)
  : Add annotations to data
- [`assign_auto_phase_clusters()`](https://whtns.github.io/numbatHelpers/reference/assign_auto_phase_clusters.md)
  : Assign auto-generated phase_level and phase-named clusters to a
  Seurat object
- [`assign_designated_phase_clusters()`](https://whtns.github.io/numbatHelpers/reference/assign_designated_phase_clusters.md)
  : Label clusters with phases at the chosen resolution
- [`assign_phase_cluster_at_resolution()`](https://whtns.github.io/numbatHelpers/reference/assign_phase_cluster_at_resolution.md)
  : Label clusters with cell-cycle phases at one resolution
- [`assign_phase_clusters()`](https://whtns.github.io/numbatHelpers/reference/assign_phase_clusters.md)
  : Perform clustering analysis
- [`auto_phase_level()`](https://whtns.github.io/numbatHelpers/reference/auto_phase_level.md)
  : Auto-generate a cell-cycle phase label per cluster
- [`binom_test_clone_percent()`](https://whtns.github.io/numbatHelpers/reference/binom_test_clone_percent.md)
  : Binomial test of clone share per cluster
- [`build_cluster_dictionary()`](https://whtns.github.io/numbatHelpers/reference/build_cluster_dictionary.md)
  : Build the cluster dictionary from marker genes
- [`calc_silhouette()`](https://whtns.github.io/numbatHelpers/reference/calc_silhouette.md)
  : Silhouette widths of the clusterings of one object
- [`calculate_avg_cluster_distance()`](https://whtns.github.io/numbatHelpers/reference/calculate_avg_cluster_distance.md)
  : Perform clustering analysis
- [`calculate_clone_distribution()`](https://whtns.github.io/numbatHelpers/reference/calculate_clone_distribution.md)
  : Distribution of clones across clusters
- [`chi_sq_daughter_clusters()`](https://whtns.github.io/numbatHelpers/reference/chi_sq_daughter_clusters.md)
  : Chi-squared test of clone composition across daughter clusters
- [`classify_cluster_abbreviation()`](https://whtns.github.io/numbatHelpers/reference/classify_cluster_abbreviation.md)
  : Classify a single cluster's abbreviation from its ranked marker
  genes
- [`collect_all_markers()`](https://whtns.github.io/numbatHelpers/reference/collect_all_markers.md)
  : Cluster markers for every sample, written to Excel
- [`collect_clusters_from_seus()`](https://whtns.github.io/numbatHelpers/reference/collect_clusters_from_seus.md)
  : Collect cluster sizes from several Seurat objects
- [`collect_markers()`](https://whtns.github.io/numbatHelpers/reference/collect_markers.md)
  : Cluster markers for one sample
- [`compare_cluster_composition()`](https://whtns.github.io/numbatHelpers/reference/compare_cluster_composition.md)
  : Compare cluster composition across SCNA types or processing stages
- [`compare_cluster_continuous_var()`](https://whtns.github.io/numbatHelpers/reference/compare_cluster_continuous_var.md)
  : Compare a continuous variable across clusters
- [`compare_markers()`](https://whtns.github.io/numbatHelpers/reference/compare_markers.md)
  : Compare marker expression across phase-labelled clusters
- [`compplot_feature_and_clusters()`](https://whtns.github.io/numbatHelpers/reference/compplot_feature_and_clusters.md)
  : Generate a feature plot
- [`debranch_seus()`](https://whtns.github.io/numbatHelpers/reference/debranch_seus.md)
  : Split filtered objects into per-branch objects
- [`derive_pseudobulk_subtype_scores()`](https://whtns.github.io/numbatHelpers/reference/derive_pseudobulk_subtype_scores.md)
  : Calculate scores for the given data
- [`dummy_cluster_order()`](https://whtns.github.io/numbatHelpers/reference/dummy_cluster_order.md)
  : Make a placeholder cluster order
- [`export_paper_cluster_orders()`](https://whtns.github.io/numbatHelpers/reference/export_paper_cluster_orders.md)
  : Export the paper cluster orders as one wide row per integration (for
  review)
- [`find_cluster_pairwise_distance()`](https://whtns.github.io/numbatHelpers/reference/find_cluster_pairwise_distance.md)
  : Pairwise cell-cycle distance between clusters
- [`get_cluster_composition()`](https://whtns.github.io/numbatHelpers/reference/get_cluster_composition.md)
  : Retrieve cluster composition for one Seurat object
- [`get_cluster_markers()`](https://whtns.github.io/numbatHelpers/reference/get_cluster_markers.md)
  : Retrieve top marker genes for one Seurat object
- [`make_cc_plot()`](https://whtns.github.io/numbatHelpers/reference/make_cc_plot.md)
  : Create a plot visualization
- [`make_cell_cycle_plot()`](https://whtns.github.io/numbatHelpers/reference/make_cell_cycle_plot.md)
  : Create a plot visualization
- [`make_clone_distribution_figure()`](https://whtns.github.io/numbatHelpers/reference/make_clone_distribution_figure.md)
  : Figure of clone distribution across clusters
- [`make_clustree_for_clone_comparison()`](https://whtns.github.io/numbatHelpers/reference/make_clustree_for_clone_comparison.md)
  : Clustree coloured by clone proportions for a clone pair
- [`make_clustrees_for_sample()`](https://whtns.github.io/numbatHelpers/reference/make_clustrees_for_sample.md)
  : Clustrees for every consecutive clone pair of a sample
- [`make_faded_umap_plots()`](https://whtns.github.io/numbatHelpers/reference/make_faded_umap_plots.md)
  : Create a plot visualization
- [`make_leng_sce()`](https://whtns.github.io/numbatHelpers/reference/make_leng_sce.md)
  : SingleCellExperiment from the Leng et al. FUCCI data
- [`make_paper_clone_per_cluster_table()`](https://whtns.github.io/numbatHelpers/reference/make_paper_clone_per_cluster_table.md)
  : % of w_scna / wo_scna cells per cell-state cluster (Table S10A-C)
- [`plot_cc()`](https://whtns.github.io/numbatHelpers/reference/plot_cc.md)
  : Cell-cycle scatter coloured by cluster
- [`plot_cc_space_plot()`](https://whtns.github.io/numbatHelpers/reference/plot_cc_space_plot.md)
  : Create a plot visualization
- [`plot_clone_cc_plots()`](https://whtns.github.io/numbatHelpers/reference/plot_clone_cc_plots.md)
  : Cell-cycle distribution of clones
- [`plot_clone_pearls()`](https://whtns.github.io/numbatHelpers/reference/plot_clone_pearls.md)
  : Pearl plot of clones across clusters
- [`plot_distribution_of_clones_across_clusters()`](https://whtns.github.io/numbatHelpers/reference/plot_distribution_of_clones_across_clusters.md)
  : plot distribution of clones across clusters
- [`plot_distribution_of_clones_pearls()`](https://whtns.github.io/numbatHelpers/reference/plot_distribution_of_clones_pearls.md)
  : Create a plot visualization
- [`plot_markers_by_cell_cycle()`](https://whtns.github.io/numbatHelpers/reference/plot_markers_by_cell_cycle.md)
  : Violin plots of marker genes by cell-cycle phase
- [`plot_markers_in_sample()`](https://whtns.github.io/numbatHelpers/reference/plot_markers_in_sample.md)
  : Create a plot visualization
- [`plot_phase_distribution_of_all_samples_by_scna()`](https://whtns.github.io/numbatHelpers/reference/plot_phase_distribution_of_all_samples_by_scna.md)
  : Phase distribution by SCNA for several samples
- [`plot_putative_marker_across_samples()`](https://whtns.github.io/numbatHelpers/reference/plot_putative_marker_across_samples.md)
  : Create a plot visualization
- [`plot_rb_subtype_expression()`](https://whtns.github.io/numbatHelpers/reference/plot_rb_subtype_expression.md)
  : Create a plot visualization
- [`plot_seu_clusters_and_markers()`](https://whtns.github.io/numbatHelpers/reference/plot_seu_clusters_and_markers.md)
  : Clusters and their marker genes
- [`poster_plot_markers()`](https://whtns.github.io/numbatHelpers/reference/poster_plot_markers.md)
  : Create a plot visualization
- [`prep_seu_branch()`](https://whtns.github.io/numbatHelpers/reference/prep_seu_branch.md)
  : Re-process a per-branch Seurat object
- [`pull_branches()`](https://whtns.github.io/numbatHelpers/reference/pull_branches.md)
  : Extract or pull specific data elements
- [`pull_cluster_orders()`](https://whtns.github.io/numbatHelpers/reference/pull_cluster_orders.md)
  : Perform clustering analysis
- [`pull_common_markers()`](https://whtns.github.io/numbatHelpers/reference/pull_common_markers.md)
  : Extract or pull specific data elements
- [`pull_stem_cell_markers()`](https://whtns.github.io/numbatHelpers/reference/pull_stem_cell_markers.md)
  : Extract or pull specific data elements
- [`pull_subtype_genes()`](https://whtns.github.io/numbatHelpers/reference/pull_subtype_genes.md)
  : Extract or pull specific data elements
- [`read_cluster_dictionary()`](https://whtns.github.io/numbatHelpers/reference/read_cluster_dictionary.md)
  : Read the cluster dictionary
- [`read_giotti_genes()`](https://whtns.github.io/numbatHelpers/reference/read_giotti_genes.md)
  : Load or read data from file
- [`read_liu_lu_supp_tables()`](https://whtns.github.io/numbatHelpers/reference/read_liu_lu_supp_tables.md)
  : Load or read data from file
- [`read_mps()`](https://whtns.github.io/numbatHelpers/reference/read_mps.md)
  : Load or read data from file
- [`read_paper_cluster_order()`](https://whtns.github.io/numbatHelpers/reference/read_paper_cluster_order.md)
  : Read the cell-state labels of one paper integration from sqlite
- [`read_resolution_dictionary()`](https://whtns.github.io/numbatHelpers/reference/read_resolution_dictionary.md)
  : Read resolution dictionary from SQLite
- [`read_zinovyev_genes()`](https://whtns.github.io/numbatHelpers/reference/read_zinovyev_genes.md)
  : Load or read data from file
- [`replay_cluster_score_means()`](https://whtns.github.io/numbatHelpers/reference/replay_cluster_score_means.md)
  : Replay the hypoxia split's round-1 sweep to recover per-cluster
  score means
- [`run_speckle()`](https://whtns.github.io/numbatHelpers/reference/run_speckle.md)
  : speckle test of cluster proportions between clones
- [`run_speckle_for_set()`](https://whtns.github.io/numbatHelpers/reference/run_speckle_for_set.md)
  : speckle tests for several samples
- [`run_velocity()`](https://whtns.github.io/numbatHelpers/reference/run_velocity.md)
  : RNA velocity of a per-branch object
- [`save_cc_space_plot_from_path()`](https://whtns.github.io/numbatHelpers/reference/save_cc_space_plot_from_path.md)
  : Create a plot visualization
- [`score_clusters_up_down()`](https://whtns.github.io/numbatHelpers/reference/score_clusters_up_down.md)
  : Calculate scores for the given data
- [`score_pca()`](https://whtns.github.io/numbatHelpers/reference/score_pca.md)
  : Distance between clones in PCA space
- [`score_stachelek()`](https://whtns.github.io/numbatHelpers/reference/score_stachelek.md)
  : Calculate scores for the given data
- [`score_whole_pseudobulks()`](https://whtns.github.io/numbatHelpers/reference/score_whole_pseudobulks.md)
  : Calculate scores for the given data
- [`set_paper_cluster_order()`](https://whtns.github.io/numbatHelpers/reference/set_paper_cluster_order.md)
  : Write the cell-state labels of one paper integration to sqlite
- [`split_seu_by_branch()`](https://whtns.github.io/numbatHelpers/reference/split_seu_by_branch.md)
  : Split one sample into per-branch objects
- [`table_cluster_markers()`](https://whtns.github.io/numbatHelpers/reference/table_cluster_markers.md)
  : presto marker tables for resolutions 0.2-1.0
- [`table_distribution_of_clones_across_clusters()`](https://whtns.github.io/numbatHelpers/reference/table_distribution_of_clones_across_clusters.md)
  : Perform clustering analysis
- [`tabulate_clone_percent()`](https://whtns.github.io/numbatHelpers/reference/tabulate_clone_percent.md)
  : Clone percentages per cluster with binomial tests
- [`upsert_resolution_dictionary()`](https://whtns.github.io/numbatHelpers/reference/upsert_resolution_dictionary.md)
  : Upsert resolution dictionary into SQLite

## Database helpers

The project SQLite database (batch_hashes.sqlite).

- [`add_batch_hash_metadata()`](https://whtns.github.io/numbatHelpers/reference/add_batch_hash_metadata.md)
  : Add batch hash metadata column
- [`add_hash_metadata()`](https://whtns.github.io/numbatHelpers/reference/add_hash_metadata.md)
  : Hash a Seurat object's cells and record it in the project database
- [`encode_cluster_order_to_hash_table()`](https://whtns.github.io/numbatHelpers/reference/encode_cluster_order_to_hash_table.md)
  : Store cluster orders in the project database
- [`init_seu_metadata_db()`](https://whtns.github.io/numbatHelpers/reference/init_seu_metadata_db.md)
  : Initialise all metadata tables (idempotent)
- [`list_seu_objects()`](https://whtns.github.io/numbatHelpers/reference/list_seu_objects.md)
  : List all tracked Seurat objects
- [`make_filepaths_unique_in_hashes_table()`](https://whtns.github.io/numbatHelpers/reference/make_filepaths_unique_in_hashes_table.md)
  : De-duplicate the hashes table
- [`read_batch_hashes()`](https://whtns.github.io/numbatHelpers/reference/read_batch_hashes.md)
  : Batch hashes of a stored object
- [`read_cell_barcodes_from_db()`](https://whtns.github.io/numbatHelpers/reference/read_cell_barcodes_from_db.md)
  : Read retained cell barcodes for a Seurat object from the database
- [`read_cell_scores_from_db()`](https://whtns.github.io/numbatHelpers/reference/read_cell_scores_from_db.md)
  : Read cached per-cell module scores for a Seurat object from the
  database
- [`read_cluster_orders_table()`](https://whtns.github.io/numbatHelpers/reference/read_cluster_orders_table.md)
  : Read stored cluster orders
- [`read_seu_hash()`](https://whtns.github.io/numbatHelpers/reference/read_seu_hash.md)
  : Read rows of the hashes table
- [`read_seu_path()`](https://whtns.github.io/numbatHelpers/reference/read_seu_path.md)
  : Path of the object with a given hash
- [`save_cell_barcodes_to_db()`](https://whtns.github.io/numbatHelpers/reference/save_cell_barcodes_to_db.md)
  : Save retained cell barcodes for a Seurat object to the database
- [`save_cell_scores_to_db()`](https://whtns.github.io/numbatHelpers/reference/save_cell_scores_to_db.md)
  : Save per-cell module scores for a Seurat object to the database
- [`set_final_seus()`](https://whtns.github.io/numbatHelpers/reference/set_final_seus.md)
  : Filtered objects of the selected samples

## Paper figures and tables

Figure and table builders of the retinoblastoma study.

- [`add_image_slide()`](https://whtns.github.io/numbatHelpers/reference/add_image_slide.md)
  : Add a two-image slide to a PowerPoint
- [`collate_clone_distribution_tables()`](https://whtns.github.io/numbatHelpers/reference/collate_clone_distribution_tables.md)
  : Combine per-sample clone-distribution tables
- [`collate_sample_summary()`](https://whtns.github.io/numbatHelpers/reference/collate_sample_summary.md)
  : Collate per-sample summary PDFs from multiple figure targets
- [`compile_subtype_violins()`](https://whtns.github.io/numbatHelpers/reference/compile_subtype_violins.md)
  : Combine per-sample subtype violin plots
- [`make_pdf_montages()`](https://whtns.github.io/numbatHelpers/reference/make_pdf_montages.md)
  : Montage numbat plots and heatmaps per sample
- [`make_table_s01()`](https://whtns.github.io/numbatHelpers/reference/make_table_s01.md)
  : Supplementary table S1: per-sample QC summary
- [`make_table_s02()`](https://whtns.github.io/numbatHelpers/reference/make_table_s02.md)
  : Supplementary table S2
- [`make_table_s03()`](https://whtns.github.io/numbatHelpers/reference/make_table_s03.md)
  : Supplementary table S3: per-sample cluster summary
- [`make_table_s05()`](https://whtns.github.io/numbatHelpers/reference/make_table_s05.md)
  : Supplementary table S5: clone percentages in the integrated objects
- [`make_table_s07()`](https://whtns.github.io/numbatHelpers/reference/make_table_s07.md)
  : Supplementary table S7: cluster-by-clone percentages
- [`make_table_s08()`](https://whtns.github.io/numbatHelpers/reference/make_table_s08.md)
  : Supplementary table S8: genes in each SCNA segment
- [`make_table_s09()`](https://whtns.github.io/numbatHelpers/reference/make_table_s09.md)
  : Supplementary table S9
- [`make_table_s10()`](https://whtns.github.io/numbatHelpers/reference/make_table_s10.md)
  : Supplementary table S10
- [`montage_images()`](https://whtns.github.io/numbatHelpers/reference/montage_images.md)
  : Tile images into one PDF
- [`paired_plots_to_pptx()`](https://whtns.github.io/numbatHelpers/reference/paired_plots_to_pptx.md)
  : Create a plot visualization
- [`plot_fig_01()`](https://whtns.github.io/numbatHelpers/reference/plot_fig_01.md)
  : Figure 1
- [`plot_fig_02()`](https://whtns.github.io/numbatHelpers/reference/plot_fig_02.md)
  : Figure 2
- [`plot_fig_03()`](https://whtns.github.io/numbatHelpers/reference/plot_fig_03.md)
  : Create a plot visualization
- [`plot_fig_03_09()`](https://whtns.github.io/numbatHelpers/reference/plot_fig_03_09.md)
  : Create a plot visualization
- [`plot_fig_03_afterall()`](https://whtns.github.io/numbatHelpers/reference/plot_fig_03_afterall.md)
  : Create a plot visualization
- [`plot_fig_04_05()`](https://whtns.github.io/numbatHelpers/reference/plot_fig_04_05.md)
  : Create a plot visualization
- [`plot_fig_04_05_panels()`](https://whtns.github.io/numbatHelpers/reference/plot_fig_04_05_panels.md)
  : Panels for figures 4 and 5
- [`plot_fig_04_07()`](https://whtns.github.io/numbatHelpers/reference/plot_fig_04_07.md)
  : Create a plot visualization
- [`plot_fig_04_afterall()`](https://whtns.github.io/numbatHelpers/reference/plot_fig_04_afterall.md)
  : Create a plot visualization
- [`plot_fig_07_08()`](https://whtns.github.io/numbatHelpers/reference/plot_fig_07_08.md)
  : Create a plot visualization
- [`plot_fig_08d()`](https://whtns.github.io/numbatHelpers/reference/plot_fig_08d.md)
  : Create a plot visualization
- [`plot_fig_09_10()`](https://whtns.github.io/numbatHelpers/reference/plot_fig_09_10.md)
  : Figures 9 and 10
- [`plot_fig_s06a()`](https://whtns.github.io/numbatHelpers/reference/plot_fig_s06a.md)
  : Create supplementary figure s06a (SCNA ideograms for all samples)
- [`plot_fig_s08()`](https://whtns.github.io/numbatHelpers/reference/plot_fig_s08.md)
  : Create a plot visualization
- [`plot_fig_s09()`](https://whtns.github.io/numbatHelpers/reference/plot_fig_s09.md)
  : Create a plot visualization
- [`plot_fig_s10()`](https://whtns.github.io/numbatHelpers/reference/plot_fig_s10.md)
  : Create a plot visualization
- [`plot_fig_s20()`](https://whtns.github.io/numbatHelpers/reference/plot_fig_s20.md)
  : Create a plot visualization
- [`plot_fig_s25()`](https://whtns.github.io/numbatHelpers/reference/plot_fig_s25.md)
  : Create a plot visualization
- [`plot_figure_collage()`](https://whtns.github.io/numbatHelpers/reference/plot_figure_collage.md)
  : Assemble a per-sample figure collage (heatmap + CC scatter + clone
  tree + distribution)
- [`reroute_done_to_results_pdf()`](https://whtns.github.io/numbatHelpers/reference/reroute_done_to_results_pdf.md)
  : Combine per-sample Numbat PDFs from the results directory into one
  file
- [`rescale_and_clean_plots()`](https://whtns.github.io/numbatHelpers/reference/rescale_and_clean_plots.md)
  : Create a plot visualization

## Pipeline utilities

Helpers for targets pipelines and small utilities.

- [`all_same_sign()`](https://whtns.github.io/numbatHelpers/reference/all_same_sign.md)
  : Test whether all values share one sign

- [`annotables_to_grange()`](https://whtns.github.io/numbatHelpers/reference/annotables_to_grange.md)
  : GRCh38 gene annotation as GRanges

- [`compare_infercnv()`](https://whtns.github.io/numbatHelpers/reference/compare_infercnv.md)
  : Pick one sample from a list of Seurat objects (stub)

- [`interleave_lists()`](https://whtns.github.io/numbatHelpers/reference/interleave_lists.md)
  : Interleave two lists

- [`make_corresponding_states_dictionary()`](https://whtns.github.io/numbatHelpers/reference/make_corresponding_states_dictionary.md)
  : Split a corresponding-states table by file

- [`make_pearls_plot()`](https://whtns.github.io/numbatHelpers/reference/make_pearls_plot.md)
  : Create a plot visualization

- [`merge_orders()`](https://whtns.github.io/numbatHelpers/reference/merge_orders.md)
  : Merge named cluster-order lists

- [`myreadxl()`](https://whtns.github.io/numbatHelpers/reference/myreadxl.md)
  : Read every sheet of an Excel file into a named list of tibbles

- [`plot_exp_roll_annotated()`](https://whtns.github.io/numbatHelpers/reference/plot_exp_roll_annotated.md)
  : numbat's rolling-expression panel with a sequencing-depth bar

- [`plot_pcnv_by_nsnp()`](https://whtns.github.io/numbatHelpers/reference/plot_pcnv_by_nsnp.md)
  : Create a plot visualization

- [`plot_pcnv_by_reads()`](https://whtns.github.io/numbatHelpers/reference/plot_pcnv_by_reads.md)
  : Create a plot visualization

- [`print_table_tally()`](https://whtns.github.io/numbatHelpers/reference/print_table_tally.md)
  : Print a tally table

- [`pull_cells_matching_expression()`](https://whtns.github.io/numbatHelpers/reference/pull_cells_matching_expression.md)
  : Extract or pull specific data elements

- [`rename_target()`](https://whtns.github.io/numbatHelpers/reference/rename_target.md)
  : Rename a target in a targets store

- [`reorder_within()`](https://whtns.github.io/numbatHelpers/reference/reorder_within.md)
  : Reorder a factor within groups (for faceted bar plots)

- [`scale_x_reordered()`](https://whtns.github.io/numbatHelpers/reference/scale_x_reordered.md)
  :

  x scale for
  [`reorder_within()`](https://whtns.github.io/numbatHelpers/reference/reorder_within.md)
  labels

- [`scale_y_reordered()`](https://whtns.github.io/numbatHelpers/reference/scale_y_reordered.md)
  :

  y scale for
  [`reorder_within()`](https://whtns.github.io/numbatHelpers/reference/reorder_within.md)
  labels

- [`score_and_vlnplot_seu()`](https://whtns.github.io/numbatHelpers/reference/score_and_vlnplot_seu.md)
  : Create a plot visualization

- [`send_pipeline_notification()`](https://whtns.github.io/numbatHelpers/reference/send_pipeline_notification.md)
  : Email a pipeline-finished notice

- [`split_label_line()`](https://whtns.github.io/numbatHelpers/reference/split_label_line.md)
  : Break a comma-separated label over several lines

- [`split_vector_into_overlapping_chunks()`](https://whtns.github.io/numbatHelpers/reference/split_vector_into_overlapping_chunks.md)
  : Split a vector into overlapping windows

- [`tidy_eval_arrange()`](https://whtns.github.io/numbatHelpers/reference/tidy_eval_arrange.md)
  : Arrange with tidy evaluation

- [`window()`](https://whtns.github.io/numbatHelpers/reference/window.md)
  : Sliding windows over a vector

## Deprecated

Still exported for old scripts; each page names the replacement.

- [`diffex_groups_old()`](https://whtns.github.io/numbatHelpers/reference/diffex_groups_old.md)
  : Differential expression between two groups of cells (deprecated)
- [`heatmap_marker_genes_debug()`](https://whtns.github.io/numbatHelpers/reference/heatmap_marker_genes_debug.md)
  : Marker heatmap from explicit gene lists (deprecated)
- [`make_numbat_heatmaps_old()`](https://whtns.github.io/numbatHelpers/reference/make_numbat_heatmaps_old.md)
  : Old numbat heatmap from one numbat result (deprecated)
- [`make_rb_scna_ideograms_old()`](https://whtns.github.io/numbatHelpers/reference/make_rb_scna_ideograms_old.md)
  : Karyogram from a consensus segment file (deprecated)
- [`not_sure_what_this_does()`](https://whtns.github.io/numbatHelpers/reference/not_sure_what_this_does.md)
  : Old assembly of supplementary figure S7 (deprecated)
- [`plot_effect_of_filtering_old()`](https://whtns.github.io/numbatHelpers/reference/plot_effect_of_filtering_old.md)
  : Create a plot visualization
- [`plot_effect_of_regression_old()`](https://whtns.github.io/numbatHelpers/reference/plot_effect_of_regression_old.md)
  : Effect of regression on clustering, old layout (deprecated)
- [`pull_cluster_orders2()`](https://whtns.github.io/numbatHelpers/reference/pull_cluster_orders2.md)
  : Read cluster orders from a JSON file (deprecated)
