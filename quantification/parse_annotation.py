#!/usr/bin/python
from operator import itemgetter
import re
import concurrent.futures
if __package__:
    from .util import sync_reference_name
else:
    from util import sync_reference_name
##########
def split_and_sort_exons(gene_exons_dict):
    new_gene_exons_dict = {}
    for chr_name in gene_exons_dict:
        new_gene_exons_dict[chr_name] = {}
        for gene_name in gene_exons_dict[chr_name]:
            new_exon_sorted = sorted(gene_exons_dict[chr_name][gene_name], key=itemgetter(0, 1))
            i = 1
            while (i < len(new_exon_sorted)):
                if ((new_exon_sorted[i][0] == new_exon_sorted[i - 1][0]) and 
                    (new_exon_sorted[i][1] == new_exon_sorted[i - 1][1])):
                    del new_exon_sorted[i]  # Delete the repeated exon
                elif (new_exon_sorted[i][0] <= new_exon_sorted[i - 1][1]):
                    temp_exons = sorted([new_exon_sorted[i][0], new_exon_sorted[i - 1][0], new_exon_sorted[i][1], new_exon_sorted[i - 1][1]])
                    del new_exon_sorted[i - 1]  # Delete the two overlapping exons
                    del new_exon_sorted[i - 1]
                    if (temp_exons[0] == temp_exons[1]):  # Based on two exons overlap type, re-generate 2 or 3 new ones
                        new_exon_sorted.insert(i - 1, [temp_exons[1], temp_exons[2]])
                        new_exon_sorted.insert(i , [temp_exons[2] + 1, temp_exons[3]])
                    elif (temp_exons[2] == temp_exons[3]):
                        new_exon_sorted.insert(i - 1, [temp_exons[0], temp_exons[1] - 1])
                        new_exon_sorted.insert(i , [temp_exons[1], temp_exons[2]])
                    else:
                        new_exon_sorted.insert(i - 1, [temp_exons[0], temp_exons[1] - 1])
                        new_exon_sorted.insert(i, [temp_exons[1], temp_exons[2]])
                        new_exon_sorted.insert(i + 1, [temp_exons[2] + 1, temp_exons[3]])
                    new_exon_sorted = sorted(new_exon_sorted, key=itemgetter(0, 1))  # re-sort the exon positions
                else:
                    i += 1
            new_exon_sorted = sorted(new_exon_sorted, key=itemgetter(0, 1))
            new_gene_exons_dict[chr_name][gene_name] = [[start_pos,end_pos,end_pos - start_pos + 1] for [start_pos,end_pos] in new_exon_sorted if start_pos < end_pos]
    return new_gene_exons_dict


def generate_exon_indicator_for_isoform_single_gene(args):
    single_gene_raw_isoform_exons_dict,exon_list,single_gene_gene_points_dict = args
    single_gene_gene_regions_dict = {}
    for isoform_name in single_gene_raw_isoform_exons_dict:
        isoform_exons = []
        start_pos = single_gene_raw_isoform_exons_dict[isoform_name]['start_pos']
        end_pos = single_gene_raw_isoform_exons_dict[isoform_name]['end_pos']
        num_exons = len(single_gene_raw_isoform_exons_dict[isoform_name]['start_pos'])
        # Check the exon regions
        j = 0
        for i in range(len(exon_list)):
            flag = (j < num_exons)
            while (flag):
                p0 = exon_list[i][0]
                p1 = exon_list[i][1]
                if ((p0 >= start_pos[j]) and
                    (p1 <= end_pos[j])):
                    region_name = 'P' + str(single_gene_gene_points_dict[p0]) + ':' + 'P' + str(single_gene_gene_points_dict[p1])
                    temp_isoform_name = set()
                    temp_isoform_name.add(isoform_name)
                    if (region_name in single_gene_gene_regions_dict):
                        temp_isoform_name = temp_isoform_name.union(single_gene_gene_regions_dict[region_name])
                    single_gene_gene_regions_dict[region_name] = temp_isoform_name
                    isoform_exons.append(region_name)
                    flag = False
                elif (p0 <= start_pos[j]):
                    flag = False
                else:
                    j += 1
                    flag = (j < num_exons) 
        # Check the junction regions
        for i in range(len(exon_list) - 1):     # the last exon can not have any junction
            p0 = exon_list[i][0]
            p1 = exon_list[i][1]
            exon_region_name = 'P' + str(single_gene_gene_points_dict[p0]) + ':P' + str(single_gene_gene_points_dict[p1])
            if (exon_region_name not in isoform_exons):   # this exon is not in the isoform
                continue
            region_name = 'P{}:P{}'.format(str(single_gene_gene_points_dict[p0]),str(single_gene_gene_points_dict[p1]))
            for j in range(i+1,len(exon_list)):
                p0_temp = exon_list[j][0]
                p1_temp = exon_list[j][1]
                exon_region_name = 'P' + str(single_gene_gene_points_dict[p0_temp]) + ':P' + str(single_gene_gene_points_dict[p1_temp])
                if (exon_region_name not in isoform_exons):   # this exon is not in the isoform
                    continue
                if (region_name.split(':')[-1] == exon_region_name.split(':')[0]):
                    region_name += ':P{}'.format(str(single_gene_gene_points_dict[p1_temp]))
                else:
                    region_name += '-P{}:P{}'.format(str(single_gene_gene_points_dict[p0_temp]),str(single_gene_gene_points_dict[p1_temp]))
                temp_isoform_set = {isoform_name}
                if (region_name in single_gene_gene_regions_dict):
                    temp_isoform_set = temp_isoform_set.union(single_gene_gene_regions_dict[region_name])
                single_gene_gene_regions_dict[region_name] = temp_isoform_set
    return single_gene_gene_regions_dict


def generate_exon_indicator_for_isoform(gene_exons_dict, gene_points_dict, raw_isoform_exons_dict, threads):
    gene_regions = {chrom: {} for chrom in raw_isoform_exons_dict}
    genes = [(chrom, gene) for chrom, entries in raw_isoform_exons_dict.items() for gene in entries]
    args = ((raw_isoform_exons_dict[chrom][gene], gene_exons_dict[chrom][gene],
             gene_points_dict[chrom][gene]) for chrom, gene in genes)
    if threads == 1:
        for (chrom, gene), arg in zip(genes, args):
            gene_regions[chrom][gene] = generate_exon_indicator_for_isoform_single_gene(arg)
    else:
        chunksize = max(1, (len(genes) + threads - 1) // threads)
        print(f'[INFO] Using {threads} threads', flush=True)
        with concurrent.futures.ProcessPoolExecutor(max_workers=threads) as executor:
            results = executor.map(generate_exon_indicator_for_isoform_single_gene, args, chunksize=chunksize)
            for (chrom, gene), regions in zip(genes, results):
                gene_regions[chrom][gene] = regions
    return gene_regions


def parse_annotation(ref_annotation_path,threads):
    #gene_points_dict store the index of the point value in ascending order for each gene
    file_read = open(ref_annotation_path, 'r')
    gene_exons_dict, gene_points_dict, raw_isoform_exons_dict = {}, {}, {}
    for line in file_read:
        if line.lstrip()[0] == "#":
            continue
        fields = line.split('\t')
        if (fields[2] != 'exon'):
            continue
        chr_name = fields[0]
        converted_chr_name = sync_reference_name(fields[0])
        if (converted_chr_name.isnumeric()):
            chr_name = converted_chr_name
        gene_name = re.findall('gene_id "([^"]*)"', fields[8])[0]
        isoform_name = re.findall('transcript_id "([^"]*)"', fields[8])[0]
        # use 1 based index
        start_pos = int(fields[3])
        end_pos = int(fields[4])
        if start_pos > end_pos:
            continue
        gene_exons_dict.setdefault(chr_name, {}).setdefault(gene_name, set()).add((start_pos, end_pos))
        transcripts = raw_isoform_exons_dict.setdefault(chr_name, {}).setdefault(gene_name, {})
        transcripts.setdefault(isoform_name, []).append((start_pos, end_pos))
    file_read.close()

    # Keep separate transcript IDs even when their exon structures coincide.
    for chrom, genes in raw_isoform_exons_dict.items():
        gene_points_dict[chrom] = {}
        for gene, transcripts in genes.items():
            gene_points_dict[chrom][gene] = {}
            gene_exons_dict[chrom][gene] = [list(pair) for pair in gene_exons_dict[chrom][gene]]
            for isoform, positions in transcripts.items():
                positions.sort()
                transcripts[isoform] = {
                    'start_pos': [start for start, end in positions],
                    'end_pos': [end for start, end in positions],
                }
    gene_exons_dict = split_and_sort_exons(gene_exons_dict)
    # index the point position
    for chr_name in gene_exons_dict:
        for gene_name in gene_exons_dict[chr_name]:
            point_index = 0
            for [start_pos,end_pos,_] in gene_exons_dict[chr_name][gene_name]:
                for pos in [start_pos,end_pos]:
                    if pos not in gene_points_dict[chr_name][gene_name]:
                        gene_points_dict[chr_name][gene_name][pos] = point_index
                        point_index += 1
    gene_regions = generate_exon_indicator_for_isoform(
        gene_exons_dict, gene_points_dict, raw_isoform_exons_dict, threads)
    for chrom, genes in gene_regions.items():
        for gene in list(genes):
            if not genes[gene]:
                del genes[gene], gene_points_dict[chrom][gene], gene_exons_dict[chrom][gene]
    return gene_exons_dict, gene_points_dict, gene_regions
