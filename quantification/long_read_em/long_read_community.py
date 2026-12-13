import time
from pathlib import Path

import numpy as np
import pandas as pd
import scipy.sparse

from .long_read_em import prepare_long_read_em_inputs


def build_gene_connectivity_matrix(isoform_gene_dict,isoform_index_dict,num_isoforms):
    gene_index_dict = {}
    for isoform,gene in isoform_gene_dict.items():
        if gene not in gene_index_dict:
            gene_index_dict[gene] = set()
        gene_index_dict[gene].add(isoform_index_dict[isoform])
    num_genes = 0
    row = []
    col = []
    data = []
    sorted_genes = sorted(gene_index_dict.keys())
    for gene in sorted_genes:
        isoform_indices = sorted(list(gene_index_dict[gene]))
        for isoform_index in isoform_indices:
            row.append(num_genes)
            col.append(isoform_index)
            data.append(1)
        num_genes += 1
    dummy_gene = scipy.sparse.coo_matrix((data, (row, col)), shape=(num_genes, num_isoforms))
    return dummy_gene
def get_connected_components(cond_prob_matrix):
    biadjacency = scipy.sparse.csr_matrix(cond_prob_matrix)
    adjacency = scipy.sparse.bmat([[None, biadjacency], [biadjacency.T, None]], format='csr')
    adjacency.sort_indices()
    _, labels = scipy.sparse.csgraph.connected_components(adjacency,return_labels=True)
    return labels
def build_communities(isoform_gene_dict,isoform_index_dict,output_path,threads):
    cond_prob = scipy.sparse.vstack([scipy.sparse.load_npz(f'{output_path}/temp/cond_prob/{worker_id}_cond_prob.npz') for worker_id in range(threads)])
    cond_prob = scipy.sparse.csr_matrix(cond_prob)
    num_LRs,num_isoforms = cond_prob.shape[0],cond_prob.shape[1]
    dummy_gene = build_gene_connectivity_matrix(isoform_gene_dict,isoform_index_dict,num_isoforms)
    cond_prob_matrix = scipy.sparse.vstack([cond_prob,dummy_gene])
    labels = get_connected_components(cond_prob_matrix)
    LR_labels,isoform_labels = labels[:num_LRs],labels[cond_prob_matrix.shape[0]:]
    Path(output_path, 'temp', 'community').mkdir(parents=True, exist_ok=True)
    np.save(f'{output_path}/temp/community/LR_labels.npy', LR_labels)
    np.save(f'{output_path}/temp/community/isoform_labels.npy', isoform_labels)


def prepare_long_read_communities(isoform_len_dict, isoform_gene_dict, output_path, threads):
    isoform_index_dict = {name: i for i, name in enumerate(sorted(isoform_len_dict))}
    prepare_long_read_em_inputs(pd.Series(isoform_len_dict), isoform_index_dict, threads, output_path)
    print('[INFO] Start constructing the community...', flush=True)
    start = time.time()
    build_communities(isoform_gene_dict, isoform_index_dict, output_path, threads)
    print('[INFO] Done in %.3f s' % (time.time() - start), flush=True)
