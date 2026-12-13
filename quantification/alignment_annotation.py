from intervaltree import IntervalTree


def build_alignment_interval_index(gene_exons_dict, gene_points_dict):
    print('[INFO] Building the exon interval index...', flush=True)
    gene_range = {}
    gene_interval_tree_dict = {}
    for chrom, genes in gene_points_dict.items():
        gene_range[chrom] = []
        gene_interval_tree_dict[chrom] = {}
        for gene, points in genes.items():
            coords = list(points)
            gene_range[chrom].append([gene, coords[0], coords[-1]])
            tree = IntervalTree()
            for start, end, _ in gene_exons_dict[chrom][gene]:
                # GTF intervals include both endpoints. IntervalTree excludes the upper bound.
                tree.addi(start, end + 1)
            gene_interval_tree_dict[chrom][gene] = tree
    return gene_range, gene_interval_tree_dict
