#!/usr/bin/python
import re
import bisect
if __package__:
    from .util import sync_reference_name
    from . import config
else:
    from util import sync_reference_name
    import config


### Extract the SAM read information
##########
def parse_read_line(line):

    fields = line.split('\t')
    read_name = fields[0]
    rname = fields[2]
    converted_chr_name = sync_reference_name(rname)
    if (converted_chr_name.isnumeric()):
        rname = converted_chr_name
    read_start_pos = int(fields[3])
    cigar_field = fields[5]
    read_len_list = []
    if (cigar_field != '*'):
        cigar_list = re.split(r'(M|N|I|D|S|=|X|H|P)', cigar_field)
        seg_len = 0
        M = 1
        for idx in range(len(cigar_list)//2):
            if (cigar_list[2 * idx + 1] in ['M','=','X']):
                if (M == 0):  # Mode is changed
                    read_len_list.append(seg_len)
                    seg_len = 0
                seg_len += int(cigar_list[2 * idx])
                M = 1
            elif (cigar_list[2 * idx + 1] == 'N'):
                if (M == 1):  # Mode is changed
                    read_len_list.append(seg_len)
                    seg_len = 0
                seg_len += int(cigar_list[2 * idx])
                M = 0
            elif (cigar_list[2 * idx + 1] == 'D'):  # Deletion from reference
                if (M == 0):  # Mode is changed
                    read_len_list.append(seg_len)
                    seg_len = 0
                seg_len += int(cigar_list[2 * idx])
                M = 1
            elif (cigar_list[2 * idx + 1] in ['I','S','H']):  # Insertion in reference
                if (M == 0):  # Mode is changed
                    read_len_list.append(seg_len)
                    seg_len = 0
        read_len_list.append(seg_len)                
    read_len_list = [i for i in read_len_list if i!=0]

    # Extract the cell or spot barcode and UMI.
    barcode = None
    umi = None
    if config.sc_mode or config.st_mode:
        if config.barcode_in_readname:
            # flexiplex appends BARCODE and UMI to read name using barcode_separator
            # e.g. "readname_ACGTACGT_ACGTAC"  →  barcode=ACGTACGT, umi=ACGTAC
            sep = config.barcode_separator
            parts = read_name.rsplit(sep, 2)
            if len(parts) == 3:
                barcode = parts[1]
                umi = parts[2]
        else:
            # Read CB and UB from optional SAM fields (columns 12+)
            cb_prefix = config.cb_tag + ':Z:'
            ub_prefix = config.umi_tag + ':Z:'
            for field in fields[11:]:
                if field.startswith(cb_prefix):
                    barcode = field[len(cb_prefix):].strip()
                elif field.startswith(ub_prefix):
                    umi = field[len(ub_prefix):].strip()
        # Strip 10x GEM group suffix (e.g. "ACGTACGT-1" → "ACGTACGT")
        if barcode is not None:
            barcode = re.sub(r'-\d+$', '', barcode)

    return [read_name, read_start_pos, rname, read_len_list, barcode, umi]
##########


### Compute the mapped read length
##########
def calculate_mapped_read_length(read_len_list):
    
    M= 1
    read_len = 0
    for i in read_len_list:
        if (M == 1):
            read_len += i
        M = 1 - M
    if M == 1:
        raise Exception('Warning: Invalid CIGAR format: ' + str(read_len_list)) 
        
    return read_len


def compute_overlapped_length(region_dict,seg_start,seg_end):
    seg_length = seg_end - seg_start + 1
    total_length = max(seg_end,region_dict['end']) - min(seg_start,region_dict['start']) + 1
    overlapped_length = region_dict['length'] + seg_length - total_length
    return overlapped_length

##########
def map_read_to_region(read_start_pos,read_len_list,points_dict,gene_interval_tree,gene_region_dict,READ_JUNC_MIN_MAP_LEN):
    tolerance = config.isoform_boundary_tolerance
    junc_tolerance = config.junction_boundary_tolerance
    read_segments = []
    curr_pos = read_start_pos
    for i in range(len(read_len_list)):
        if i % 2 == 0:
            read_segments.append([curr_pos,curr_pos+read_len_list[i]-1])
        curr_pos += read_len_list[i]
    all_possible_exon_regions = []
    for i in range(len(read_segments)):
        [seg_start,seg_end] = read_segments[i]
        if seg_end - seg_start < READ_JUNC_MIN_MAP_LEN:
            return '',0,1
    for j in range(len(read_segments)):
        [seg_start,seg_end] = read_segments[j]
        exons = [[exon.begin,exon.end - 1] for exon in gene_interval_tree.overlap(seg_start-junc_tolerance,seg_end+junc_tolerance)]
        possible_exon_regions = []
        if len(exons) > 0:
            exons = sorted(exons,key=lambda exon:exon[0],reverse=True)
            for exon_start_idx in range(len(exons)):
                temp_exon_regions = []
                [exon_start,exon_end] = exons[exon_start_idx]
                if j != len(read_segments) - 1:
                    if not abs(exon_end - seg_end) <= junc_tolerance:
                        continue
                if j == len(read_segments) - 1:
                    if exon_end < seg_end and seg_end - exon_end > tolerance:
                        continue
                exon_region_name = 'P{}:P{}'.format(points_dict[exon_start],points_dict[exon_end])
                temp_exon_regions.append({'start':exon_start,'end':exon_end,'length':exon_end - exon_start + 1,'region':exon_region_name})
                curr_region_start,curr_region_end = exon_start,exon_end
                for [exon_start,exon_end] in exons[exon_start_idx + 1:]:
                    if exon_end == curr_region_start:
                        exon_region_name = 'P{}:{}'.format(points_dict[exon_start],exon_region_name)
                        curr_region_start = exon_start
                        temp_exon_regions.append({'start':exon_start,'end':curr_region_end,'length':curr_region_end - exon_start + 1,'region':exon_region_name})
                    elif curr_region_start - exon_end <= junc_tolerance:
                        exon_region_name = 'P{}:P{}-{}'.format(points_dict[exon_start],points_dict[exon_end],exon_region_name)
                        curr_region_start = exon_start
                        temp_exon_regions.append({'start':exon_start,'end':curr_region_end,'length':curr_region_end - exon_start + 1,'region':exon_region_name})
                    else:
                        break
                for exon_region in temp_exon_regions:
                    exon_start = exon_region['start']
                    if j!= 0:
                        if not (abs(exon_start - seg_start) <= junc_tolerance):
                            continue
                    if j == 0:
                        if exon_start > seg_start and exon_start - seg_start > tolerance:
                            continue
                    possible_exon_regions.append(exon_region)
        all_possible_exon_regions.append(possible_exon_regions)
    for possible_exon_regions in all_possible_exon_regions:
        if len(possible_exon_regions) == 0:
            return '',0,1
    best_regions = []
    for read_segment,possible_exon_regions in zip(read_segments,all_possible_exon_regions):
        [seg_start,seg_end] = read_segment
        if len(best_regions) == 0:
            for region_dict in possible_exon_regions:
                new_connected_region = region_dict['region']
                new_overlapped_length =  compute_overlapped_length(region_dict,seg_start,seg_end)
                new_mapped_region_length = region_dict['length']
                best_regions.append((new_connected_region,new_overlapped_length,new_mapped_region_length))
            best_regions = sorted(best_regions,key=lambda x:(x[1],x[1]/x[2]),reverse=True)
        else:
            new_best_regions = []
            for (connected_region,overlapped_length,mapped_region_length) in best_regions:
                for region_dict in possible_exon_regions:
                    if int(connected_region.split(':')[-1][1:]) < int(region_dict['region'].split(':')[0][1:]):
                        new_connected_region = '{}-{}'.format(connected_region,region_dict['region'])
                        new_overlapped_length = overlapped_length + compute_overlapped_length(region_dict,seg_start,seg_end)
                        new_mapped_region_length = mapped_region_length + region_dict['length']
                        new_best_regions.append((new_connected_region,new_overlapped_length,new_mapped_region_length))
            best_regions = sorted(new_best_regions,key=lambda x:(x[1],x[1]/x[2]),reverse=True)
    for (connected_region,overlapped_length,mapped_region_length) in best_regions:
        if connected_region in gene_region_dict:
            return connected_region,overlapped_length,mapped_region_length
    
    return '',0,1


### Map read to gene regions
##########
def map_read(gene_points_dict,gene_interval_tree_dict,gene_regions_dict, 
             start_pos_list, start_gname_list, end_pos_list, end_gname_list,
             READ_JUNC_MIN_MAP_LEN, CHR_LIST,parsed_line):
    read_name, read_start_pos, rname, read_len_list = parsed_line[0], parsed_line[1], parsed_line[2], parsed_line[3]
    tolerance = 20
    mapping = {'read_name':read_name,'read_mapped':False,'mapping_area':[]}
    if (rname not in CHR_LIST):
        return mapping
    if ((len(read_len_list) % 2) == 0):  # CIGAR should start and end in non-gap tag
        return mapping
    read_end_pos = read_start_pos - 1
    for i in read_len_list:
        read_end_pos += i
    read_length = calculate_mapped_read_length(read_len_list)
    mapping['read_length'] = read_length
    mapping['read_pos'] = (read_start_pos,read_end_pos)
    if read_end_pos - read_start_pos > 2 * tolerance:
        start_index = bisect.bisect_right(start_pos_list[rname], read_start_pos+tolerance)
        end_index = bisect.bisect_left(end_pos_list[rname], read_end_pos-tolerance)
    else:
        start_index = bisect.bisect_right(start_pos_list[rname], read_start_pos+2)
        end_index = bisect.bisect_left(end_pos_list[rname], read_end_pos-2)
    gene_candidates = (set(end_gname_list[rname][end_index:]) & set(start_gname_list[rname][:start_index])) 
    best_overlapped_length = 0
    best_mapped_region_length = 1
    best_regions = []
    best_genes = []
    gene_candidates = sorted(list(gene_candidates))
    for gname in gene_candidates:
        points_dict = gene_points_dict[rname][gname]
        gene_interval_tree = gene_interval_tree_dict[rname][gname]
        temp_region,temp_overlapped_length,temp_mapped_region_length= map_read_to_region(read_start_pos,read_len_list,points_dict,gene_interval_tree,gene_regions_dict[rname][gname],READ_JUNC_MIN_MAP_LEN)

        if temp_region == '':
            continue
        if abs(temp_overlapped_length-best_overlapped_length) <= 2:
            if abs(temp_mapped_region_length - best_mapped_region_length) <= 2:
                best_regions.append(temp_region)
                best_overlapped_length = temp_overlapped_length
                best_mapped_region_length = temp_mapped_region_length
                best_genes.append(gname)
            elif temp_mapped_region_length < best_mapped_region_length:
                best_regions = [temp_region]
                best_overlapped_length = temp_overlapped_length
                best_mapped_region_length = temp_mapped_region_length
                best_genes = [gname]                
        else:
            if temp_overlapped_length > best_overlapped_length:
                best_regions = [temp_region]
                best_overlapped_length = temp_overlapped_length
                best_mapped_region_length = temp_mapped_region_length
                best_genes = [gname]
    if (len(best_regions) !=0):
        mapping['read_mapped'] = True
        for best_gene,best_region in zip(best_genes,best_regions):
            mapping['mapping_area'].append({'chr_name':rname,'gene_name':best_gene,'region_name':best_region})
    return mapping
