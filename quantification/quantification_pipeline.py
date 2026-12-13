import datetime
import os
import re
import shutil
from tempfile import TemporaryDirectory
import time
from operator import itemgetter
from pathlib import Path

import dill as pickle

if __package__:
    from . import config
    from .long_read_em.long_read_community import prepare_long_read_communities
    from .alignment_parser import process_long_read_alignments
    from .parse_annotation import parse_annotation
    from .alignment_annotation import build_alignment_interval_index
    from .per_barcode_em_quantification import run_sc_em_quantification, run_st_em_quantification
else:
    import config
    from long_read_em.long_read_community import prepare_long_read_communities
    from alignment_parser import process_long_read_alignments
    from parse_annotation import parse_annotation
    from alignment_annotation import build_alignment_interval_index
    from per_barcode_em_quantification import run_sc_em_quantification, run_st_em_quantification


def map_and_parse_long_reads(long_read_alignment_file_path,READ_JUNC_MIN_MAP_LEN,CHR_LIST,output_path,threads,multi_mapping_filtering):
    print('[INFO] Mapping long read to regions...',flush=True)
    start_time = time.time()
    if multi_mapping_filtering != 'no_filtering':
        import pysam

        filtered = os.path.join(output_path, 'temp_lr.sam')
        sorted_sam = os.path.join(output_path, 'temp_lr.sorted.sam')
        quality = ['-q', '10'] if multi_mapping_filtering == 'unique_only' else []
        pysam.view('-F', '2820', *quality, '-@', str(threads), '-h', '-o', filtered,
                   long_read_alignment_file_path, catch_stdout=False)
        pysam.sort(filtered, '-@', str(threads), '-m', '3G', '-o', sorted_sam)
        long_read_alignment_file_path = sorted_sam
    process_long_read_alignments(long_read_alignment_file_path,READ_JUNC_MIN_MAP_LEN,output_path,threads,CHR_LIST)
    end_time = time.time()
    print('[INFO] Done in %.3f s'%(end_time-start_time),flush=True)   


def parse_isoform_annotation(annotation):
    isoform_exon_dict = {}
    isoform_gene_dict = {}
    strand_dict = {}
    with open(annotation,'r') as f:
        for line in f:
            if line.lstrip()[0] == "#":
                continue
            fields = line.split('\t')
            if (fields[2] != 'exon'):
                continue
            strand = fields[6]
            gene_name = re.findall('gene_id "([^"]*)"', fields[8])[0]
            isoform_name = re.findall('transcript_id "([^"]*)"', fields[8])[0]
            start_pos = int(fields[3])
            end_pos = int(fields[4])
            if isoform_name not in isoform_exon_dict:
                isoform_exon_dict[isoform_name] = []
            isoform_gene_dict[isoform_name] = gene_name
            isoform_exon_dict[isoform_name].append([start_pos,end_pos])
            if strand != '+' or strand != '-':
                strand = '+'
            strand_dict[gene_name] = strand
    for isoform in isoform_exon_dict:
        isoform_exon_dict[isoform] = sorted(isoform_exon_dict[isoform],key=lambda x:(x[0],x[1]))
    isoform_len_dict = {}
    for isoform in isoform_exon_dict:
        isoform_len_dict[isoform] = 0
        for exon in isoform_exon_dict[isoform]:
            isoform_len_dict[isoform] += exon[1] - exon[0] + 1
    return isoform_len_dict,isoform_exon_dict,strand_dict,isoform_gene_dict


def prepare_quantification_annotation(ref_file_path, output_path, threads):
    print('[INFO] Parsing reference annotation...', flush=True)
    start_time = time.time()
    gene_exons_dict, gene_points_dict, LR_gene_regions_dict = parse_annotation(ref_file_path, threads)
    gene_range, gene_interval_tree_dict = build_alignment_interval_index(
        gene_exons_dict, gene_points_dict)
    print('[INFO] Done in %.3f s' % (time.time() - start_time), flush=True)
    isoform_len_dict,isoform_exon_dict,strand_dict,isoform_gene_dict = parse_isoform_annotation(ref_file_path)

    start_pos_list, end_pos_list, start_gname_list, end_gname_list = {}, {}, {}, {}
    CHR_LIST = list(gene_range.keys())
    for rname in CHR_LIST:     
        # Sort based on start position
        temp_list = sorted(gene_range[rname], key=itemgetter(1))
        start_pos_list[rname] = [temp_list[j][1] for j in range(len(temp_list))]
        start_gname_list[rname] = [temp_list[j][0] for j in range(len(temp_list))]
        # Sort based on end position
        temp_list = sorted(gene_range[rname], key=itemgetter(2))
        end_pos_list[rname] = [temp_list[j][2] for j in range(len(temp_list))]
        end_gname_list[rname] = [temp_list[j][0] for j in range(len(temp_list))]
    Path(f'{output_path}/temp/LR_alignments_dict/').mkdir(exist_ok=True,parents=True)
    for rname in gene_points_dict:
        dic = [gene_points_dict[rname],gene_interval_tree_dict[rname],LR_gene_regions_dict[rname],start_pos_list[rname],end_pos_list[rname],start_gname_list[rname],end_gname_list[rname]]
        with open(f'{output_path}/temp/LR_alignments_dict/{rname}','wb') as f:
            pickle.dump(dic,f)
    with open(f'{output_path}/temp/LR_alignments_dict/isoform_dict','wb') as f:
        pickle.dump([isoform_len_dict,isoform_exon_dict,strand_dict],f)
    return CHR_LIST, isoform_len_dict, isoform_gene_dict


def run_long_read_quantification(ref_file_path, long_read_alignment_file_path, output_path,
                        threads, multi_mapping_filtering, read_junc_min_map_len):
    sam_size = os.stat(long_read_alignment_file_path).st_size
    if sam_size < 100 * 1024 * 1024:
        threads = 1

    print('[INFO] Preprocessing...', flush=True)
    Path(output_path).mkdir(parents=True, exist_ok=True)
    with TemporaryDirectory(dir=output_path, prefix='.miniTEQuant-') as work_dir:
        _run_long_read_pipeline(ref_file_path, long_read_alignment_file_path, work_dir,
                            threads, multi_mapping_filtering, read_junc_min_map_len)
        result = 'ST_output' if config.st_mode else 'SC_output'
        source = Path(work_dir, result)
        target = Path(output_path, result)
        if not source.is_dir():
            raise RuntimeError(f'Quantification produced no {result} directory')
        previous = Path(work_dir, 'previous')
        if target.exists():
            target.rename(previous)
        try:
            source.rename(target)
        except OSError:
            if previous.exists():
                previous.rename(target)
            raise
        tag = 'ST-EM' if config.st_mode else 'SC-EM'
        print(f'[{tag}] Results written to: {target}', flush=True)


def _run_long_read_pipeline(ref_file_path, long_read_alignment_file_path, output_path,
                        threads, multi_mapping_filtering, read_junc_min_map_len):
    chromosomes, isoform_len_dict, isoform_gene_dict = prepare_quantification_annotation(
        ref_file_path, output_path, threads)
    map_and_parse_long_reads(long_read_alignment_file_path, read_junc_min_map_len, chromosomes,
                   output_path, threads, multi_mapping_filtering)
    shutil.rmtree(Path(output_path, 'temp', 'LR_alignments_dict'))
    print(f'[INFO] Processing long reads data done at {datetime.datetime.now()}')
    print('[INFO] Starting isoform quantification pipeline...', flush=True)
    prepare_long_read_communities(isoform_len_dict, isoform_gene_dict, output_path, threads)
    if config.st_mode:
        run_st_em_quantification(
            output_path=output_path,
            isoform_gene_dict=isoform_gene_dict,
            isoform_len_dict=isoform_len_dict,
            max_iter=config.max_em_iterations,
            threads=threads,
            barcode_whitelist_path=config.barcode_whitelist_path,
            tissue_positions_path=config.tissue_positions_path,
        )
    elif config.sc_mode:
        run_sc_em_quantification(
            output_path=output_path,
            isoform_gene_dict=isoform_gene_dict,
            isoform_len_dict=isoform_len_dict,
            max_iter=config.max_em_iterations,
            threads=threads,
        )
