# Writes _pkgdown.yml with every help topic in exactly one reference section.
# Run from the package root after roxygen: python3 data-raw/make_pkgdown_yml.py
# A topic goes to its @family section; topics without one are placed by name.
import glob, re, os

SECTIONS = [  # (title, description, family concept, name regex)
 ('numbat I/O', 'Find, read and plot numbat output.', 'numbat I/O',
  r'^(retrieve_numbat|retrieve_snakemake|retrieve_current_param|numbatHelpers_example|make_all_numbat|qc_numbat|numbat_complete_rounds|numbat_match_round|numbat_round|collate_iteration|convert_numbat|retrieve_numbat_plot|retrieve_segmentation)'),
 ('Clone labels and SCNA tables', 'Name subclones by their copy-number changes and store the labels.', 'clone labels and SCNA tables',
  r'(scna|clone_label|simplif|^simplify|_arm|arms|^numbat_|^split_by_cnv|segment|^pull_scna|^select_1|^select_16|^subset_to_1|^subset_to_16|^extract_full_segmentation|^append_clone|^retrieve_genes_in_cis|chrom_instab|^calculate_6p)'),
 ('Heatmaps and clone trees', 'numbat heatmaps, clone trees, karyograms and marker heatmaps.', 'heatmaps and clone trees',
  r'(heatmap|tree|ideogram|karyo|^plot_numbat|^plot_variability|^plot_bulks|^make_annoHighlight|^numeric_col_fun|^make_gistic|^plot_tcga|^make_numbat)'),
 ('Differential expression', 'Clone and cluster differential expression.', 'differential expression',
  r'(diffex|volcano|comparison|^clean_diffex|^tabulate_diffex|^tally_num|^plot_gene_clone|^make_pairwise|^select_genes|^diffex|^clone_diff|^cluster_diff|^find_diffex)'),
 ('Enrichment', 'Gene-set enrichment and recurrence across samples.', 'enrichment',
  r'(enrich|^ora_|^gse|oncoprint|recurren|kooi|^label_enrichment|^prep_for_enrichment|^table_and_plot|^compile_cis_trans|^plot_venn)'),
 ('Cell types', 'Cell-type annotation and marker panels.', 'cell types',
  r'(celltype|cell_type|plae|^composite_celltypes|^score_binary|^check_cluster_marker|^plot_cluster_markers_by_cell|^score_samples_for|^reference_)'),
 ('Hypoxia', 'Hypoxia scores and hypoxia-based subsets.', 'hypoxia',
  r'(hypoxia|^subset_seu_by_expression)'),
 ('Integration', 'Integrating samples, diploid references and S9 clone pairs.', 'integration',
  r'(integrat|^s9_|^assemble_|^merge_hypoxia|^subset_seu_by_clones|^make_s9|^read_s9|^seu_integrate|^plot_diploid|^convert_v5|^convert_seu_to_scanpy)'),
 ('Seurat QC and filtering', 'Cell QC, read depth and filtering.', 'Seurat QC and filtering',
  r'(filter|qc|depth|^drop_|^regress|^prep_unfiltered|^get_cell_qc|^retrieve_cell_stats|^collect_study|^plot_study|^read_cells_to_remove|^remove_non_tumor|^plot_feature|^check_MYCN|^get_merged|^check_merged|^get_metadata|^parse_metadata|^extract_seu|^bulk_extract|^make_sample_exclusion|^score_filtration|^plot_effect_of)'),
 ('Cell cycle and clusters', 'Cell-cycle phases, cluster orders and cluster composition.', 'cell cycle and clusters',
  r'(cell_cycle|^plot_cc|cc_|phase|cluster|clustree|^plot_clone_pearls|^calculate_clone|^score_pca|^calc_silhouette|^run_speckle|^dummy_cluster|^make_clone_distribution|^plot_distribution|^table_distribution|^make_faded|^plot_markers|^collect_markers|^collect_all_markers|^get_cluster|^compare_markers|^make_leng|^pull_branches|^split_seu_by_branch|^debranch|^prep_seu_branch|^run_velocity|^score_whole|^score_stachelek|^derive_pseudobulk|^pull_subtype|^pull_stem|^pull_common|^plot_putative|^poster_plot|^plot_rb_subtype|^annotate_seu_with_rb|^read_resolution|^upsert_resolution|^read_mps|^read_giotti|^read_zinovyev|^read_liu_lu|^binom_test|^tabulate_clone_percent|^make_cc_plot|^save_cc_space)'),
 ('Database helpers', 'The project SQLite database (batch_hashes.sqlite).', 'database helpers',
  r'(db|sqlite|hash|^read_seu|^read_batch|^encode_cluster|^read_cluster_orders|^drop_cluster_orders|^save_cell|^read_cell|^make_filepaths_unique|^init_seu_metadata|^list_seu_objects|^set_final_seus)'),
 ('Paper figures and tables', 'Figure and table builders of the retinoblastoma study.', 'paper figures and tables',
  r'(^plot_fig|^make_table|paper|^compile_subtype|^montage|^make_pdf_montages|collage|^collate_|^plot_figure_collage|^make_expression_heatmap_comparison|^add_image_slide|^paired_plots|^rb_scna_frequency|^plot_study_metadata|^rescale_and_clean|^reroute_done|^plot_filtering)'),
 ('Pipeline utilities', 'Helpers for targets pipelines and small utilities.', 'pipeline utilities', r'.'),
 ('Deprecated', 'Still exported for old scripts; each page names the replacement.', 'deprecated', r'^$'),
]

topics = []
for f in sorted(glob.glob('man/*.Rd')):
    t = open(f).read()
    if re.search(r'\\keyword\{internal\}', t): continue
    name = re.search(r'\\name\{([^}]*)\}', t).group(1)
    concepts = re.findall(r'\\concept\{([^}]*)\}', t)
    topics.append((name, concepts))

placed = {s[0]: [] for s in SECTIONS}
for name, concepts in topics:
    sec = None
    for title, _, fam, _ in SECTIONS:
        if fam in concepts: sec = title; break
    if sec is None:
        for title, _, fam, rx in SECTIONS:
            if fam == 'deprecated': continue
            if re.search(rx, name): sec = title; break
    placed[sec].append(name)

def q(x):
    return "'" + x.replace("'", "''") + "'"

out = ["url: https://whtns.github.io/numbatHelpers/", "template:", "  bootstrap: 5", "", "navbar:", "  structure:",
       "    left: [intro, reference, articles, news]", "",
       "articles:", "- title: Guides", "  contents:", "  - getting-started", "",
       "reference:"]
for title, desc, _, _ in SECTIONS:
    names = sorted(placed[title])
    if not names: continue
    out += ["- title: " + q(title), "  desc: " + q(desc), "  contents:"]
    out += ["  - " + q(n) for n in names]
open('_pkgdown.yml', 'w').write('\n'.join(out) + '\n')
for title, *_ in SECTIONS: print('%-28s %d' % (title, len(placed[title])))
