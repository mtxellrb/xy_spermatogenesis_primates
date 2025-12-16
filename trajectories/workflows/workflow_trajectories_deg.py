######################################################################################
#A.SET ENVIRONMENT AND IMPORT SYS,OS
###################################################################################### 
from gwf import Workflow
from gwf import AnonymousTarget
import sys, os, re
import gzip
import pandas as pd
import numpy as np
gwf = Workflow()

######################################################################################
#B.FUNCTIONS AND TEMPLATES
######################################################################################

def get_trajectories(in_file,out_path,gene,num_knots,num_splines):
    inputs = {'in_file': in_file}
    outputs = {'output_files': [f'{out_path}posterior_predictions_{num_splines}_{gene}.tsv',f'{out_path}posterior_estimates_beta_all_{num_splines}_{gene}.tsv']}
    options = {"account":"primatescrna","memory": "30g","walltime":"00:30:00"}
    spec = f''' 
		python /home/mtxellrb/testis_singlecell/Workspaces/mtxellrb/t2t_assemblies/backup/scripts/run_trajectories.py {inputs['in_file']} {out_path} {gene} {num_knots} {num_splines}'''
    return AnonymousTarget(
        inputs=inputs,
        outputs=outputs,
        options=options,
        spec=spec
    )

def concat_files(in_files_list,in_files,out_file):
    inputs = {}
    outputs = {'out_file': out_file}
    options = {"account":"primatescrna","walltime":"00:30:00"}
    spec = f''' 
		cat_many_headers {in_files} > {outputs['out_file']}'''
    return AnonymousTarget(
        inputs=inputs,
        outputs=outputs,
        options=options,
        spec=spec
    )


######################################################################################
#D.CODE
###################################################################################### 

path_adata = f'/home/mtxellrb/testis_singlecell/Workspaces/mtxellrb/t2t_assemblies/adata_orth_chimp_bon_mac_lncrna/human_ref/sctransform_cluster_cell_class/'

# X genes

num_knots = 100
num_splines = 7

for cell_class in ["Xcells","Ycells"]:

    out_files_concat_all = []

    for gene_group in ["x","y","aut"]:
    
        df_genes = pd.read_csv(f"{path_adata}{gene_group}_genes.tsv",sep="\t") 

        in_file = f"{path_adata}adata_df_{gene_group}_{cell_class}.tsv"

        idx = 0 
        idx_name = 0

        out_files_concat = []

        for gene in df_genes["gene"]:

            out_path = f'/home/mtxellrb/testis_singlecell/Workspaces/mtxellrb/t2t_assemblies/gene_traj_updated_clusters_deg_{cell_class}_new/human_ref/normtotal_logtransform/{gene}/'
            if not os.path.exists(out_path):
                os.makedirs(out_path)

            gwf.target_from_template(f'get_trajectories_{gene}_{cell_class}',
                get_trajectories(in_file,out_path,gene,num_knots,num_splines))

            out_files_concat.append(f'{out_path}posterior_predictions_{num_splines}_{gene}.tsv')

            if gene_group == "aut":

                idx += 1
                idx_name += 1

                if idx == 100:

                    posterior_pred_concat = f'/home/mtxellrb/testis_singlecell/Workspaces/mtxellrb/t2t_assemblies/gene_traj_updated_clusters_deg_{cell_class}_new/human_ref/normtotal_logtransform/posterior_predictions_{num_splines}_{gene_group}_{idx_name}.tsv'
                    out_files_concat_all.append(posterior_pred_concat)

                    gwf.target_from_template(f'concat_post_pred_{idx_name}_{cell_class}',
                        concat_files(out_files_concat," ".join(out_files_concat),posterior_pred_concat))

                    idx = 0
                    out_files_concat = []

        if gene_group != "aut":

            posterior_pred_concat = f'/home/mtxellrb/testis_singlecell/Workspaces/mtxellrb/t2t_assemblies/gene_traj_updated_clusters_deg_{cell_class}_new/human_ref/normtotal_logtransform/posterior_predictions_{num_splines}_{gene_group}.tsv'
                
            gwf.target_from_template(f'concat_post_pred_{gene_group}_{cell_class}',
                concat_files(out_files_concat," ".join(out_files_concat),posterior_pred_concat))

            out_files_concat_all.append(posterior_pred_concat)

    posterior_pred_concat_all = f'/home/mtxellrb/testis_singlecell/Workspaces/mtxellrb/t2t_assemblies/gene_traj_updated_clusters_deg_{cell_class}_new/human_ref/normtotal_logtransform/posterior_predictions_{num_splines}.tsv'
                    
    gwf.target_from_template(f'concat_post_pred_joint_{cell_class}',
        concat_files(out_files_concat_all," ".join(out_files_concat_all),posterior_pred_concat_all))

