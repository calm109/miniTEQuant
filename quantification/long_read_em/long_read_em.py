from .read_isoform_conditional_probability import calculate_conditional_probabilities, calculate_sm_factors
import pickle
import pandas as pd
import gc
import glob
if '.' in __package__:
    from .. import config
else:
    import config

def get_isoform_df(isoform_len_df,expression_dict):
    theta_df = pd.Series(expression_dict) 
    isoform_df = pd.DataFrame({'isoform_len':isoform_len_df,'theta':theta_df})
    isoform_df = isoform_df.fillna(0)
    return isoform_df
def prepare_long_read_em_inputs(isoform_len_df,isoform_index_dict,threads,output_path):
    expression_dict = {}
    read_len_dist_dict = {}
    for fpath in glob.glob(f'{output_path}/temp/LR_alignments/dist_*_*'):
        with open(fpath,'rb') as f:
            [new_read_len_dist_dict,new_expression_dict] = pickle.load(f)
        for isoform in new_expression_dict:
            if isoform not in expression_dict:
                expression_dict[isoform] = 0
            expression_dict[isoform] += new_expression_dict[isoform]
        for read_len in new_read_len_dist_dict:
            if read_len not in read_len_dist_dict:
                read_len_dist_dict[read_len] = 0
            read_len_dist_dict[read_len] += new_read_len_dist_dict[read_len]
    read_len_dist = pd.Series(read_len_dist_dict).to_frame()
    read_len_dist.columns = ['PDF']
    read_len_dist = read_len_dist.sort_index(ascending=True)
    isoform_df = get_isoform_df(isoform_len_df,expression_dict)
    del isoform_len_df
    del expression_dict
    gc.collect()
    Sm_dict = calculate_sm_factors(read_len_dist,isoform_df)
    if config.read_len_dist_sm_dict_path is not None:
        with open(config.read_len_dist_sm_dict_path,'rb') as f:
            [read_len_dist,Sm_dict] = pickle.load(f)
    calculate_conditional_probabilities(threads,output_path,isoform_df,isoform_index_dict,read_len_dist,Sm_dict)
