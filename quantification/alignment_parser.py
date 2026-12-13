import multiprocessing as mp
import os
import pickle
from functools import partial
from pathlib import Path

if __package__:
    from . import config
    from .parse_alignment import map_read, parse_read_line
else:
    import config
    from parse_alignment import map_read, parse_read_line


def collect_read_isoform_info(output_path,gene_regions_read_mapping,LR_gene_regions_dict):
    with open(f'{output_path}/temp/LR_alignments_dict/isoform_dict','rb') as f:
        [isoform_len_dict,isoform_exon_dict,strand_dict] = pickle.load(f)
    reads_isoform_info = {}
    expression_dict = {}
    for rname in gene_regions_read_mapping:
        for gname in gene_regions_read_mapping[rname]:
            for region in gene_regions_read_mapping[rname][gname]:
                for read_mapping in gene_regions_read_mapping[rname][gname][region]:
                    read_start, _ = read_mapping['read_pos']
                    read_name = read_mapping['read_name']
                    if read_name not in reads_isoform_info:
                        reads_isoform_info[read_name] = {}
                    for isoform in LR_gene_regions_dict[rname][gname][region]: 
                        # assign non-zero expression isoform
                        if isoform not in expression_dict:
                            expression_dict[isoform] = 0
                        isoform_len = isoform_len_dict[isoform]
                        start_offset = 0
                        for [exon_start,exon_end] in isoform_exon_dict[isoform]:
                            if exon_end > read_start:
                                start_offset += read_start - exon_start + 1
                                break
                            else:
                                start_offset += exon_end - exon_start + 1
                        end_offset = isoform_len_dict[isoform] - start_offset - read_mapping['read_length']
                        if start_offset < 0:
                            start_offset = 0
                        if end_offset < 0:
                            end_offset = 0
                        if strand_dict[gname]  == '+':
                            reads_isoform_info[read_name][isoform] = [isoform_len,start_offset,end_offset]
                        else:
                            reads_isoform_info[read_name][isoform] = [isoform_len,end_offset,start_offset]
                    isoforms = LR_gene_regions_dict[rname][gname][region]
                    for isoform in isoforms:
                        expression_dict[isoform] += 1 / len(isoforms)
    return reads_isoform_info, expression_dict


def summarize_read_length_distribution(reads_isoform_info):
    read_len_dict = {}
    read_len_dist_dict = {}
    for read in reads_isoform_info:
        max_read_len  = 0
        for isoform,[isoform_len,f_end,t_end] in reads_isoform_info[read].items():
            read_len = isoform_len -  f_end - t_end
            if read_len > max_read_len:
                max_read_len = read_len
        read_len_dict[read] = max_read_len
        if max_read_len not in read_len_dist_dict:
            read_len_dist_dict[max_read_len] = 0
        read_len_dist_dict[max_read_len] += 1
    return read_len_dict,read_len_dist_dict

def process_alignment_chunk(alignment_file_path, READ_JUNC_MIN_MAP_LEN,map_f,CHR_LIST,output_path,aln_line_marker):
    if hasattr(os, "nice"):
        os.nice(10)
    Path(f'{output_path}/temp/LR_alignments/').mkdir(exist_ok=True,parents=True)
    start_file_pos,end_file_pos,worker_id = aln_line_marker
    batch_id = 0
    points_dict,interval_tree_dict, gene_regions_dict,\
        start_pos_list, start_gname_list, end_pos_list, end_gname_list = {},{},{},{},{},{},{}
    with open(alignment_file_path, 'r') as aln_file:
        local_gene_regions_read_pos = {}
        local_cb_umi_map = {}   # read_name -> (barcode, UMI)
        aln_file.seek(start_file_pos)
        max_buffer_size = 1e5
        buffer_size = 0
        while True:
            line = aln_file.readline()
            if aln_file.tell() > end_file_pos or not line:
                break
            try:
                if line[0] == '@':
                    continue
                fields = line.split('\t')
                if (fields[2] == '*'):
                    continue
                aln_line = parse_read_line(line)
                rname = aln_line[2]
                if rname not in points_dict:
                    points_dict,interval_tree_dict,start_pos_list, start_gname_list, end_pos_list, end_gname_list = {},{},{},{},{},{}
                    with open(f'{output_path}/temp/LR_alignments_dict/{rname}','rb') as f:
                        [points_dict[rname],interval_tree_dict[rname],gene_regions_dict[rname],start_pos_list[rname],end_pos_list[rname],start_gname_list[rname],end_gname_list[rname]] = pickle.load(f)
                mapping = map_f(points_dict,interval_tree_dict, gene_regions_dict,
                    start_pos_list, start_gname_list, end_pos_list, end_gname_list,
                    READ_JUNC_MIN_MAP_LEN, CHR_LIST,aln_line)
                if (mapping['read_mapped']):
                    for mapping_area in mapping['mapping_area']:
                        rname,gname,region_name = mapping_area['chr_name'],mapping_area['gene_name'],mapping_area['region_name']

                        if rname not in local_gene_regions_read_pos:
                            local_gene_regions_read_pos[rname] = {}
                        if gname not in local_gene_regions_read_pos[rname]:
                            local_gene_regions_read_pos[rname][gname] = {}
                        if region_name not in local_gene_regions_read_pos[rname][gname]:
                            local_gene_regions_read_pos[rname][gname][region_name] = []
                        local_gene_regions_read_pos[rname][gname][region_name].append(mapping)
                        buffer_size += 1
                    # SC/ST mode: record cell barcode and UMI for this read
                    if config.sc_mode or config.st_mode:
                        read_name = aln_line[0]
                        local_cb_umi_map[read_name] = (aln_line[4], aln_line[5])
            except Exception:
                continue
            if buffer_size > max_buffer_size:
                reads_isoform_info,expression_dict = collect_read_isoform_info(output_path,local_gene_regions_read_pos,gene_regions_dict)
                read_len_dict,read_len_dist_dict = summarize_read_length_distribution(reads_isoform_info)
                with open(f'{output_path}/temp/LR_alignments/reads_{worker_id}_{batch_id}','wb') as f:
                    pickle.dump([reads_isoform_info,read_len_dict],f)
                with open(f'{output_path}/temp/LR_alignments/dist_{worker_id}_{batch_id}','wb') as f:
                    pickle.dump([read_len_dist_dict,expression_dict],f)
                if config.sc_mode or config.st_mode:
                    with open(f'{output_path}/temp/LR_alignments/cb_umi_{worker_id}_{batch_id}','wb') as f:
                        pickle.dump(local_cb_umi_map,f)
                    local_cb_umi_map = {}
                batch_id += 1
                del reads_isoform_info
                del expression_dict
                local_gene_regions_read_pos = {}
                buffer_size = 0
        if buffer_size > 0:
            reads_isoform_info,expression_dict = collect_read_isoform_info(output_path,local_gene_regions_read_pos,gene_regions_dict)
            read_len_dict,read_len_dist_dict = summarize_read_length_distribution(reads_isoform_info)
            with open(f'{output_path}/temp/LR_alignments/reads_{worker_id}_{batch_id}','wb') as f:
                pickle.dump([reads_isoform_info,read_len_dict],f)
            with open(f'{output_path}/temp/LR_alignments/dist_{worker_id}_{batch_id}','wb') as f:
                pickle.dump([read_len_dist_dict,expression_dict],f)
            if config.sc_mode or config.st_mode:
                with open(f'{output_path}/temp/LR_alignments/cb_umi_{worker_id}_{batch_id}','wb') as f:
                    pickle.dump(local_cb_umi_map,f)


def split_alignment_into_chunks(alignment_file_path,threads):
    '''
    Split the sam file into THREADS chunks
    !Split by read
    '''
    with open(alignment_file_path,'r') as f:
        while True:
            line = f.readline()
            if line[0] != '@':
                header_size = f.tell()
                break
    file_stats = os.stat(alignment_file_path)
    total_bytes = file_stats.st_size-header_size
    chunksize, extra = divmod(total_bytes, threads)
    if extra:
        chunksize += 1
    byte_marker = []
    with open(alignment_file_path,'r') as f:
        for i in range(threads):
            if i == 0:
                start_offset = 0
                for line in f:
                    if line[0] != '@':
                        break
                    start_offset += len(line)
            else:
                f.seek(header_size+i*chunksize)
                f.readline()
                start_offset = f.tell()
            byte_marker.append(start_offset)
    byte_marker.append(total_bytes+header_size)
    aln_line_marker = []
    for i in range(threads):
         aln_line_marker.append((byte_marker[i],byte_marker[i+1],i))
    return aln_line_marker

def process_long_read_alignments(alignment_file_path,READ_JUNC_MIN_MAP_LEN,output_path,threads,CHR_LIST):
    worker = partial(process_alignment_chunk, alignment_file_path, READ_JUNC_MIN_MAP_LEN,
                     map_read, CHR_LIST, output_path)
    markers = split_alignment_into_chunks(alignment_file_path, threads)
    if threads == 1:
        worker(markers[0])
    else:
        with mp.Pool(threads) as pool:
            pool.map(worker, markers)
