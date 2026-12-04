# Adds @param lines for arguments missing from existing roxygen blocks.
import re, glob
D = {
 ('celltype_marker_support','lognorm'): 'Optional precomputed log-normalised matrix and UMI totals (list with `m` and `umi`); computed from `assay` if `NULL`.',
 ('filter_input_by_region','oncoprint_settings'): 'Table of per-region settings with columns `region`, `scna`, `p_val`, `fc` and `recurrence`.',
 ('convert_numbat_pngs','n_sample'): 'Number of cells sampled for the re-drawn plots.',
 ('convert_numbat_pngs','lim'): 'Colour-scale limit for the expression plots.',
 ('subset_to_low_hypoxia','threshold'): 'Cells with `hypoxia_score` below this are kept.',
 ('subset_to_low_hypoxia','slug'): 'Tag added to the output file name.',
 ('subset_to_low_hypoxia','...'): 'Unused.',
 ('add_hypoxia_score','seu'): 'A Seurat object.',
 ('plot_hypoxia_gene_heatmap','seu_path'): 'Path to a Seurat `.rds`; `NA` returns `NA`.',
 ('plot_hypoxia_gene_heatmap','group.by'): 'Metadata column holding the cluster assignment.',
 ('plot_hypoxia_gene_heatmap','n_genes'): 'Number of hypoxia genes shown.',
 ('subset_to_16q','file_id'): 'File name used to look up the cluster order.',
 ('check_integrated_cluster_numbers','seu_path'): 'Path to an integrated Seurat `.rds`.',
 ('drop_cluster_orders_table','sqlite_path'): 'Path to the project SQLite database (`batch_hashes.sqlite`).',
 ('make_sample_exclusion_table','normal_ctrl_samples'): 'Accessions of the normal-control samples.',
 ('plot_study_metadata','normal_ctrl_samples'): 'Accessions of the normal-control samples.',
 ('plot_integrated_1q_fig_low_hypoxia','seu_path'): 'Path to the integrated 1q Seurat `.rds`.',
 ('make_integrated_numbat_plots','seu_path'): 'Path to an integrated Seurat `.rds`.',
 ('make_integrated_numbat_plots','extension'): 'Suffix added to output file names.',
 ('.build_clustree_panel','node_colour_col'): 'Optional metadata column used to colour clustree nodes.',
 ('plot_hypoxia_score','seu_path'): 'Path to a Seurat `.rds` with `hypoxia_score` in its metadata; `NA` returns `NA`.',
 ('plot_hypoxia_score','threshold'): 'Score threshold drawn as a dashed line.',
 ('plot_distribution_of_clones_across_clusters','seu'): 'A Seurat object.',
 ('plot_distribution_of_clones_across_clusters','seu_name'): 'Title (usually the sample id).',
 ('plot_distribution_of_clones_across_clusters','var_x'): 'Metadata column for the clones (x axis).',
 ('plot_distribution_of_clones_across_clusters','var_y'): 'Metadata column for the clusters.',
 ('plot_distribution_of_clones_across_clusters','plot_type'): '`"both"`, `"clone"` or `"cluster"`: which way round to draw the proportions.',
 ('plot_distribution_of_clones_across_clusters','avg_line'): 'Optional value drawn as a reference line.',
 ('plot_distribution_of_clones_across_clusters','integrated'): 'If `TRUE`, treat `seu` as an integrated object.',
 ('plot_distribution_of_clones_across_clusters','reverse_fill'): 'Reverse the stacking order of the bars.',
 ('annotate_filter_reason','seu'): 'A Seurat object with numbat clones added.',
 ('annotate_filter_reason','sample_id'): 'Sample id.',
 ('annotate_filter_reason','mito_threshold'): 'Maximum percent mitochondrial reads.',
 ('annotate_filter_reason','nCount_threshold'): 'Minimum UMI count.',
 ('annotate_filter_reason','nFeature_threshold'): 'Minimum number of genes detected.',
 ('annotate_filter_reason','keep_ungenotyped'): 'If `TRUE`, cells numbat did not genotype are not marked for removal.',
 ('apply_filter_criteria','include_clone_na_removal'): 'Remove cells without a numbat clone (off since ungenotyped cells are kept).',
 ('read_all_hypoxia_scores','files'): 'Seurat `.rds` paths; the sample id is the file-name prefix before the first `_`.',
 ('compare_enrichment','diffex'): 'Nested list of differential-expression tables with a `symbol` column.',
 ('compare_enrichment','...'): 'Passed to [enrichment_analysis()].',
 ('plot_effect_of_filtering_old','unfiltered_seu_path'): 'Path to the unfiltered Seurat `.rds`.',
 ('plot_effect_of_filtering_old','filtered_seu_path'): 'Path to the filtered Seurat `.rds`.',
 ('plot_effect_of_filtering_old','group.by'): 'Metadata column holding the cluster assignment.',
 ('plot_effect_of_filtering','mito_threshold'): 'Mitochondrial-percent thresholds to compare.',
 ('plot_effect_of_filtering','nCount_threshold'): 'UMI-count thresholds to compare.',
 ('plot_effect_of_filtering','nFeature_threshold'): 'Gene-count thresholds to compare.',
 ('plot_effect_of_filtering','low_hypoxia_seu_path'): 'Optional path to the low-hypoxia object, drawn as an extra step.',
 ('plot_effect_of_filtering','high_hypoxia_seu_path'): 'Optional path to the high-hypoxia object.',
 ('retrieve_numbat_seurat','numbat_rds_file'): 'Path to a numbat `.rds`.',
 ('retrieve_numbat_seurat','cluster_dictionary'): 'Per-sample cluster dictionary (see [read_cluster_dictionary()]).',
 ('plot_several_diffex_clones_in_phase','enrichments'): 'Nested list of clusterProfiler results.',
 ('plot_several_diffex_clones_in_phase','scna_of_interest'): 'SCNA label used in the output file name.',
 ('plot_several_diffex_clones_in_phase','phase'): 'Phase label used in the output file name.',
 ('hypoxia_grid_marker_dotplot','sub'): 'Seurat object of the cells in one grid cell.',
 ('hypoxia_grid_marker_dotplot','grp'): 'Metadata column grouping the cells.',
 ('hypoxia_grid_marker_dotplot','title'): 'Panel title.',
 ('hypoxia_grid_marker_dotplot','n_top'): 'Marker genes shown per group.',
 ('hypoxia_grid_marker_dotplot','max_cells'): 'Above this many cells a placeholder panel is drawn instead.',
 ('integrate_s9_group','min_cells'): 'Minimum cells per sample to include it.',
 ('plot_s9_cluster_diffex','n_genes'): 'Genes shown per comparison.',
 ('plot_s9_integrations','n_genes'): 'Genes shown per comparison.',
}
COLL = 'Character vector (or list) of the per-sample PDF paths for this panel; files are matched to the sample by accession.'
for a in ['ideogram_res_s06a_unfiltered','ideogram_res_s06a_filtered','unfiltered_clone_tree_files','unfiltered_clone_trees_segments_files','filtered_clone_tree_files','filtered_clone_trees_segments_files','fig_s03a_unfiltered_plots','fig_s03a_subset_plots','unfiltered_numbat_expression','filtered_numbat_expression','unfiltered_numbat_bulk_clones','filtered_numbat_bulk_clones']:
    D[('collate_sample_summary', a)] = COLL
D[('collate_sample_summary','filtering_cell_counts_table')] = 'Optional path to the filtering cell-count CSV (see [generate_filtering_cell_counts()]).'
D[('collate_sample_summary','cell_depth_sqlite')] = 'SQLite database holding per-cell read depth.'

ns = {}; exec(open('data-raw/roxy_spec.py').read().split('\ncheck = ')[0], ns)
split_args, signature, wrap = ns['split_args'], ns['signature'], ns['wrap']
left = []
for f in sorted(glob.glob('R/*.R')):
    text = open(f).read(); L = text.split('\n'); ins = {}
    for m in re.finditer(r'^`?([A-Za-z0-9_.]+)`?\s*(<-|=)\s*function\s*\(', text, re.M):
        name = m.group(1); ln = text[:m.start()].count('\n')
        e = ln
        while e > 0 and (L[e-1].strip() == '' or (L[e-1].lstrip().startswith('#') and not L[e-1].startswith("#'"))): e -= 1
        k = e
        while k > 0 and L[k-1].startswith("#'"): k -= 1
        if k == e: continue
        block = L[k:e]
        if any('@rdname' in b or '@inheritParams' in b or '@noRd' in b for b in block): continue
        have = set()
        for b in block:
            mm = re.match(r"#' @param ([^ ]+)", b)
            if mm: have |= set(mm.group(1).split(','))
        miss = [a for a in split_args(signature(text, m.start())) if a not in have]
        if not miss: continue
        lines = []
        for a in miss:
            d = D.get((name, a))
            if not d: left.append((name, a)); continue
            lines += wrap("#' @param %s " % a, d)
        # insert after last @param (and its continuation), else before first @tag
        pos = None
        for i in range(k, e):
            if L[i].startswith("#' @param"):
                pos = i + 1
                while pos < e and re.match(r"#'\s{2,}\S", L[pos]): pos += 1
        if pos is None:
            pos = next((i for i in range(k, e) if re.match(r"#' @", L[i])), e)
        ins[pos] = ins.get(pos, []) + lines
    if ins:
        out = []
        for i, l in enumerate(L):
            out += ins.get(i, []); out.append(l)
        open(f, 'w').write('\n'.join(out))
print('not described:', left)
