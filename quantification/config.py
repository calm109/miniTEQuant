max_em_iterations = 200
isoform_boundary_tolerance = 20
junction_boundary_tolerance = 5
read_len_dist_sm_dict_path = None
long_read_cond_prob_method = 'form_2'

# Single-cell mode
sc_mode = False
barcode_in_readname = True   # True: flexiplex embeds barcode in read name
barcode_separator = '_'      # separator between readname / barcode / UMI
cb_tag = 'CB'                # SAM tag for cell barcode (used when barcode_in_readname=False)
umi_tag = 'UB'               # SAM tag for UMI (used when barcode_in_readname=False)

# Spatial transcriptomics mode
st_mode = False
barcode_whitelist_path = None  # path to spatial barcode whitelist file (one barcode per line)
tissue_positions_path = None   # path to tissue_positions.csv (Visium format)
