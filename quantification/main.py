import argparse
import os
import sys

if __package__:
    from . import config
else:
    import config


def _run_cal_te(args):
    if __package__:
        from .te_analysis.te_annotation_pipeline import run_te_annotation
        from .te_analysis.per_barcode_te_quantification import run_per_barcode_te_quantification
    else:
        from te_analysis.te_annotation_pipeline import run_te_annotation
        from te_analysis.per_barcode_te_quantification import run_per_barcode_te_quantification

    te_table_path = run_te_annotation(
        gtf=args.gtf_annotation_path,
        te_gtf=args.te_gtf_path,
        output_dir=args.output_path,
        threads=args.threads,
        first_exon_threshold=args.first_exon_threshold,
        total_threshold=args.total_threshold,
        te_overlap_threshold=args.te_overlap_threshold,
        te_ratio_threshold=args.te_ratio_threshold,
        te_feature_threshold=args.te_feature_threshold,
    )

    # --- Optional spatial TE analysis ---
    if args.st_quant is not None:
        st_te_output_dir = os.path.join(args.st_quant, "ST_output", "TE")
        run_per_barcode_te_quantification(
            te_table_path=te_table_path,
            quant_dir=args.st_quant,
            output_dir=st_te_output_dir,
            percent_threshold=args.percent_threshold,
            output_loci=args.output_loci,
            barcode_label="spot_barcode",
        )
        print(f"\n[ST-TE] Spatial TE output: {st_te_output_dir}", flush=True)

    # --- Optional single-cell TE analysis ---
    if args.sc_quant is not None:
        sc_te_output_dir = os.path.join(args.sc_quant, "SC_output", "TE")
        run_per_barcode_te_quantification(
            te_table_path=te_table_path,
            quant_dir=args.sc_quant,
            output_dir=sc_te_output_dir,
            percent_threshold=args.percent_threshold,
            output_loci=args.output_loci,
            barcode_label="cell_barcode",
        )
        print(f"\n[SC-TE] Single-cell TE output: {sc_te_output_dir}", flush=True)

    # --- Optional spatial TE analysis (external/custom quantification) ---
    if args.custom_st_quant is not None:
        custom_st_te_output_dir = os.path.join(args.output_path, "Custom_ST_TE_output")
        run_per_barcode_te_quantification(
            te_table_path=te_table_path,
            quant_dir=args.custom_st_quant,
            output_dir=custom_st_te_output_dir,
            percent_threshold=args.percent_threshold,
            output_loci=args.output_loci,
            barcode_label="spot_barcode",
        )
        print(f"\n[ST-TE] Custom spatial TE output: {custom_st_te_output_dir}", flush=True)

    # --- Optional single-cell TE analysis (external/custom quantification) ---
    if args.custom_sc_quant is not None:
        custom_sc_te_output_dir = os.path.join(args.output_path, "Custom_SC_TE_output")
        run_per_barcode_te_quantification(
            te_table_path=te_table_path,
            quant_dir=args.custom_sc_quant,
            output_dir=custom_sc_te_output_dir,
            percent_threshold=args.percent_threshold,
            output_loci=args.output_loci,
            barcode_label="cell_barcode",
        )
        print(f"\n[SC-TE] Custom single-cell TE output: {custom_sc_te_output_dir}", flush=True)

    print("\n[cal_TE] All done.", flush=True)


def build_parser():
    """Build the miniTEQuant command line parser."""
    parser = argparse.ArgumentParser(description="miniTEQuant",add_help=True)
    subparsers = parser.add_subparsers(help='sub-command help',dest="subparser_name", required=True)

    # -----------------------------------------------------------------------
    # cal_TE subcommand
    # -----------------------------------------------------------------------
    parser_te = subparsers.add_parser(
        'cal_TE',
        help='Calculate TE association for each transcript and optional per-spot or per-cell TE expression'
    )
    req_te = parser_te.add_argument_group('required arguments')
    req_te.add_argument('-gtf', '--gtf_annotation_path', type=str, required=True,
                        help='Path to transcript GTF annotation file')
    req_te.add_argument('-te_gtf', '--te_gtf_path', type=str, required=True,
                        help='Path to TE GTF annotation file (from repeatmasker_to_gtf.py)')
    req_te.add_argument('-o', '--output_path', type=str, required=True,
                        help='Output directory')

    opt_te = parser_te.add_argument_group('transcript TE annotation options')
    opt_te.add_argument('-t', '--threads', type=int, default=1,
                        help='Number of parallel worker processes for the TE overlap '
                             'computation.  Transcripts are grouped by chromosome and '
                             'distributed across workers.  threads=1 (default) runs '
                             'sequentially with no subprocess overhead.  '
                             'Recommended: use the number of chromosomes (e.g. 22 for '
                             'human autosomes) or the number of available CPU cores, '
                             'whichever is smaller.')
    # Accepted for compatibility. TE annotation always starts with zero TPM.
    opt_te.add_argument('--skip_quantification', action='store_true', help=argparse.SUPPRESS)
    opt_te.add_argument('--first_exon_threshold', type=float, default=50.0,
                        help='First-exon TE proportion threshold (%%) for TE-derived '
                             'transcript detection [default: 50.0]')
    opt_te.add_argument('--total_threshold', type=float, default=50.0,
                        help='Full-transcript TE proportion threshold (%%) for TE-derived '
                             'transcript detection [default: 50.0]')
    opt_te.add_argument('--te_overlap_threshold', type=int, default=10,
                        help='Minimum TE overlap length (bp) to distinguish Gene-alone '
                             'from TE-containing transcripts [default: 10]')
    opt_te.add_argument('--te_ratio_threshold', type=float, default=80.0,
                        help='TE proportion in full transcript (%%) for TE-alone '
                             'identification [default: 80.0]')
    opt_te.add_argument('--te_feature_threshold', type=int, default=50,
                        help='TE overlap length (bp) within TSS/TES 200 bp window '
                             'for sub-classification [default: 50]')

    opt_te_cal = parser_te.add_argument_group(
        'TE quantification options (per-spot / per-cell)'
    )
    opt_te_cal.add_argument('--percent_threshold', type=float, default=0.5,
                            help='Minimum TE-overlap proportion (overlap_length / TE_length) '
                                 'to associate a transcript with a TE. '
                                 'Applied in per-spot and per-cell modes [default: 0.5]')
    opt_te_cal.add_argument('--st_quant', type=str, default=None,
                            help='Path to the quantification output directory from a prior '
                                 'miniTEQuant quantify --st_mode run (i.e. the directory '
                                 'that contains ST_output/isoform/). '
                                 'If provided, per-spot TE metrics are computed '
                                 'and written to <st_quant>/ST_output/TE/.')
    opt_te_cal.add_argument('--sc_quant', type=str, default=None,
                            help='Path to the quantification output directory from a prior '
                                 'miniTEQuant quantify --sc_mode run (i.e. the directory '
                                 'that contains SC_output/isoform/). '
                                 'If provided, per-cell TE metrics are computed '
                                 'and written to <sc_quant>/SC_output/TE/.')
    opt_te_cal.add_argument('--custom_st_quant', type=str, default=None,
                            help='Path to a per-spot isoform quantification directory produced '
                                 'by ANY tool (not necessarily miniTEQuant), as long as it '
                                 'follows the standard 10x MEX layout (barcodes.tsv, '
                                 'features.tsv, matrix.mtx — either directly in this directory '
                                 'or under an isoform/ subdirectory). Isoform IDs must match '
                                 'the transcript_id values produced by -gtf. '
                                 'If provided, per-spot TE metrics are computed '
                                 'and written to <output_path>/Custom_ST_TE_output/.')
    opt_te_cal.add_argument('--custom_sc_quant', type=str, default=None,
                            help='Path to a per-cell isoform quantification directory produced '
                                 'by ANY tool (not necessarily miniTEQuant), as long as it '
                                 'follows the standard 10x MEX layout (barcodes.tsv, '
                                 'features.tsv, matrix.mtx — either directly in this directory '
                                 'or under an isoform/ subdirectory). Isoform IDs must match '
                                 'the transcript_id values produced by -gtf. '
                                 'If provided, per-cell TE metrics are computed '
                                 'and written to <output_path>/Custom_SC_TE_output/.')
    opt_te_cal.add_argument('--output_loci', action='store_true', default=True,
                            help='Output per-spot or per-cell TE locus counts (enabled by default). '
                                 'Files use the spot_ or cell_ prefix. Up to 500 loci are written '
                                 'as TSV, and larger matrices as sparse MEX (MTX with barcode and feature lists).')

    # -----------------------------------------------------------------------
    quantify_parser = subparsers.add_parser('quantify', aliases=['EM'],help='Isoform quantification by EM algorithm')
    required_quant = quantify_parser.add_argument_group('required named arguments for isoform quantification')
    required_quant.add_argument('-gtf','--gtf_annotation_path', type=str, help="The path of annotation file",required=True)
    required_quant.add_argument('-o','--output_path', type=str, help="The path of output directory",required=True)
    
    optional_quant = quantify_parser.add_argument_group('optional arguments')
    required_quant.add_argument('-lrsam', '--long_read_sam_path', required=True,
                                 help='Genome-aligned long-read SAM file')
    mode = quantify_parser.add_mutually_exclusive_group(required=True)
    optional_quant.add_argument('--long_read_em_method', '--EM_choice', choices=['LR', 'LIQA_modified'], default='LR',
                             help='LR and LIQA_modified select the same long-read implementation')
    optional_quant.add_argument('--multi_mapping_filtering',default='best', choices=['best', 'unique_only', 'no_filtering'], help='SAM filtering strategy')
    optional_quant.add_argument('-t','--threads',type=int, default=1,help="Number of threads")
    optional_quant.add_argument('--read_junction_min_map_length', '--READ_JUNC_MIN_MAP_LEN',type=int, default=15,help="minimum mapped read length to consider a junction")
    optional_quant.add_argument('--max_em_iterations', '--EM_SR_num_iters',type=int, default=200,help="Maximum EM iterations per cell or spot")
    optional_quant.add_argument('--isoform_boundary_tolerance', '--isoform_start_end_site_tolerance',type=int, default=20,help="Isoform Start and end site tolerance for mapping long reads")
    optional_quant.add_argument('--junction_boundary_tolerance', '--junction_site_tolerance',type=int, default=5,help="Junction site tolerance for mapping long reads")
    optional_quant.add_argument('--read_len_dist_sm_dict_path',type=str, default=None,help="The path of read length distribution for long reads")
    optional_quant.add_argument('--long_read_cond_prob_method', '--LR_cond_prob_calc',type=str, default='form_2',help="Long-read conditional probability method (default: form_2)")
    # Barcode and UMI options apply to both modes.
    barcode_options = quantify_parser.add_argument_group('barcode and UMI options for both modes')
    mode.add_argument('--sc_mode',action='store_true',default=False,
                       help="Enable single-cell mode: extract cell barcodes/UMIs and output a cell x isoform count matrix")
    barcode_options.add_argument('--barcode_in_readname',action='store_true',default=True,
                       help="Barcode/UMI embedded in read name by flexiplex (default: True). Use --no_barcode_in_readname for CB/UB SAM tags")
    barcode_options.add_argument('--no_barcode_in_readname',dest='barcode_in_readname',action='store_false',
                       help="Read barcode from CB:Z and UMI from UB:Z SAM tags instead of read name")
    barcode_options.add_argument('--barcode_separator',type=str,default='_',
                       help="Separator used by flexiplex between readname/barcode/UMI in read name (default: '_')")
    barcode_options.add_argument('--cb_tag',type=str,default='CB',
                       help="SAM tag for cell or spot barcode when not in read name (default: CB)")
    barcode_options.add_argument('--umi_tag',type=str,default='UB',
                       help="SAM tag for UMI when not in read name (default: UB)")
    barcode_options.add_argument('--umi_dedup_hamming',type=int,default=0,
                       help="Compatibility option. Per-cell and per-spot EM use exact UMI matches only.")
    spatial_options = quantify_parser.add_argument_group('spatial transcriptomics mode arguments')
    mode.add_argument('--st_mode', action='store_true', default=False,
                       help="Enable spatial transcriptomics mode: extract spot barcodes/UMIs and output "
                            "a spot x isoform count matrix. Use --barcode_in_readname / --no_barcode_in_readname "
                            "to control barcode extraction (same as single-cell mode).")
    spatial_options.add_argument('--barcode_whitelist', type=str, default=None,
                       help="Path to spatial barcode whitelist file (one barcode per line). "
                            "Only barcodes present in this list are retained in the output. "
                            "For Visium, use the tissue barcode list; for Visium HD use the filtered "
                            "tissue positions barcodes. Barcodes not in the whitelist are discarded "
                            "before quantification.")
    spatial_options.add_argument('--tissue_positions', type=str, default=None,
                       help="Path to tissue_positions.csv (Visium format: columns barcode, in_tissue, "
                            "array_row, array_col, pxl_row_in_fullres, pxl_col_in_fullres; with or without "
                            "header). Reports spot counts only. Use --barcode_whitelist to filter spots.")

    return parser


def main(argv=None):
    args = build_parser().parse_args(argv)

    if args.subparser_name == 'cal_TE':
        _run_cal_te(args)
        return

    if __package__:
        from .quantification_pipeline import run_long_read_quantification
    else:
        from quantification_pipeline import run_long_read_quantification

    config.max_em_iterations = args.max_em_iterations
    config.isoform_boundary_tolerance = args.isoform_boundary_tolerance
    config.junction_boundary_tolerance = args.junction_boundary_tolerance
    config.read_len_dist_sm_dict_path = args.read_len_dist_sm_dict_path
    config.long_read_cond_prob_method = args.long_read_cond_prob_method
    config.sc_mode = args.sc_mode
    config.st_mode = args.st_mode
    config.barcode_in_readname = args.barcode_in_readname
    config.barcode_separator = args.barcode_separator
    config.cb_tag = args.cb_tag
    config.umi_tag = args.umi_tag
    if args.umi_dedup_hamming:
        print('[WARNING] quantify uses exact UMI matching. Ignoring --umi_dedup_hamming.', file=sys.stderr)
    config.barcode_whitelist_path = args.barcode_whitelist
    config.tissue_positions_path = args.tissue_positions
    print('[INFO] Isoform quantification by miniTEQuant', flush=True)
    run_long_read_quantification(args.gtf_annotation_path, args.long_read_sam_path, args.output_path,
                        args.threads, args.multi_mapping_filtering, args.read_junction_min_map_length)


if __name__ == "__main__":
    main()
