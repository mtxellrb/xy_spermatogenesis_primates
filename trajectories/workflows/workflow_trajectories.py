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
        cd ../scripts/
		python run_trajectories.py {inputs['in_file']} {out_path} {gene} {num_knots} {num_splines}'''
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

path_adata = f'/home/mtxellrb/testis_singlecell/Workspaces/mtxellrb/t2t_assemblies/adata_orth_chimp_bon_mac_lncrna/human_ref/sctransform_cluster/'

out_files_concat_x = []
out_files_concat_beta_x = []

out_files_concat_y = []
out_files_concat_beta_y = []

out_files_concat_aut = []
out_files_concat_beta_aut = []

# X genes

in_file = f"{path_adata}adata_df_x.tsv"
df_genes = pd.read_csv(f"{path_adata}x_genes.tsv",sep="\t")

for gene in df_genes["gene"]:

    out_path = f'/home/mtxellrb/testis_singlecell/Workspaces/mtxellrb/t2t_assemblies/gene_traj_updated_clusters_new/human_ref/normtotal_logtransform/{gene}/'
    if not os.path.exists(out_path):
        os.makedirs(out_path)

    num_knots = 100
    num_splines = 7

    gwf.target_from_template(f'get_trajectories_{gene}',
        get_trajectories(in_file,out_path,gene,num_knots,num_splines))

    out_files_concat_x.append(f'{out_path}posterior_predictions_{num_splines}_{gene}.tsv')
    out_files_concat_beta_x.append(f'{out_path}posterior_estimates_beta_all_{num_splines}_{gene}.tsv')

posterior_pred_concat = f'/home/mtxellrb/testis_singlecell/Workspaces/mtxellrb/t2t_assemblies/gene_traj_updated_clusters_new/human_ref/normtotal_logtransform/posterior_predictions_{num_splines}_X.tsv'
posterior_estimates_concat = f'/home/mtxellrb/testis_singlecell/Workspaces/mtxellrb/t2t_assemblies/gene_traj_updated_clusters_new/human_ref/normtotal_logtransform/posterior_estimates_beta_all_{num_splines}_X.tsv'

gwf.target_from_template(f'concat_post_pred_x',
    concat_files(out_files_concat_x," ".join(out_files_concat_x),posterior_pred_concat))

gwf.target_from_template(f'concat_post_estimates_x',
    concat_files(out_files_concat_beta_x," ".join(out_files_concat_beta_x),posterior_estimates_concat))

# Y genes

in_file = f"{path_adata}adata_df_y.tsv"
df_genes = pd.read_csv(f"{path_adata}y_genes.tsv",sep="\t")

for gene in df_genes["gene"]:

    out_path = f'/home/mtxellrb/testis_singlecell/Workspaces/mtxellrb/t2t_assemblies/gene_traj_updated_clusters_new/human_ref/normtotal_logtransform/{gene}/'
    if not os.path.exists(out_path):
        os.makedirs(out_path)

    num_knots = 100
    num_splines = 7

    gwf.target_from_template(f'get_trajectories_{gene}',
        get_trajectories(in_file,out_path,gene,num_knots,num_splines))

    out_files_concat_y.append(f'{out_path}posterior_predictions_{num_splines}_{gene}.tsv')
    out_files_concat_beta_y.append(f'{out_path}posterior_estimates_beta_all_{num_splines}_{gene}.tsv')

posterior_pred_concat = f'/home/mtxellrb/testis_singlecell/Workspaces/mtxellrb/t2t_assemblies/gene_traj_updated_clusters_new/human_ref/normtotal_logtransform/posterior_predictions_{num_splines}_Y.tsv'
posterior_estimates_concat = f'/home/mtxellrb/testis_singlecell/Workspaces/mtxellrb/t2t_assemblies/gene_traj_updated_clusters_new/human_ref/normtotal_logtransform/posterior_estimates_beta_all_{num_splines}_Y.tsv'

gwf.target_from_template(f'concat_post_pred_y',
    concat_files(out_files_concat_y," ".join(out_files_concat_y),posterior_pred_concat))

gwf.target_from_template(f'concat_post_estimates_y',
    concat_files(out_files_concat_beta_y," ".join(out_files_concat_beta_y),posterior_estimates_concat))


# Autosomal genes

in_file = f"{path_adata}adata_df_aut.tsv"
df_genes = pd.read_csv(f"{path_adata}aut_genes.tsv",sep="\t")

index = 0
idx_name = 0

out_files_concat_all = []
posterior_estimates_concat_all = []
out_files_concat_aut = []
out_files_concat_beta_aut = [] 

for gene in df_genes["gene"]:

    out_path = f'/home/mtxellrb/testis_singlecell/Workspaces/mtxellrb/t2t_assemblies/gene_traj_updated_clusters_new/human_ref/normtotal_logtransform/{gene}/'
    if not os.path.exists(out_path):
        os.makedirs(out_path)

    num_knots = 100
    num_splines = 7

    gwf.target_from_template(f'get_trajectories_{gene}',
        get_trajectories(in_file,out_path,gene,num_knots,num_splines))

    out_files_concat_aut.append(f'{out_path}posterior_predictions_{num_splines}_{gene}.tsv')
    out_files_concat_beta_aut.append(f'{out_path}posterior_estimates_beta_all_{num_splines}_{gene}.tsv')

    index += 1
    idx_name += 1

    if index == 100:

        posterior_pred_concat = f'/home/mtxellrb/testis_singlecell/Workspaces/mtxellrb/t2t_assemblies/gene_traj_updated_clusters_new/human_ref/normtotal_logtransform/posterior_predictions_{num_splines}_aut_{idx_name}.tsv'
        posterior_estimates_concat = f'/home/mtxellrb/testis_singlecell/Workspaces/mtxellrb/t2t_assemblies/gene_traj_updated_clusters_new/human_ref/normtotal_logtransform/posterior_estimates_beta_all_{num_splines}_aut_{idx_name}.tsv'

        out_files_concat_all.append(posterior_pred_concat)
        posterior_estimates_concat_all.append(posterior_estimates_concat)

        gwf.target_from_template(f'concat_post_pred_aut_{idx_name}',
            concat_files(out_files_concat_aut," ".join(out_files_concat_aut),posterior_pred_concat))

        gwf.target_from_template(f'concat_post_estimates_aut_{idx_name}',
            concat_files(out_files_concat_beta_aut," ".join(out_files_concat_beta_aut),posterior_estimates_concat))

        index = 0
        out_files_concat_aut = []
        out_files_concat_beta_aut = [] 


out_files_concat_all.append(f'/home/mtxellrb/testis_singlecell/Workspaces/mtxellrb/t2t_assemblies/gene_traj_updated_clusters_new/human_ref/normtotal_logtransform/posterior_predictions_{num_splines}_X.tsv')
out_files_concat_all.append(f'/home/mtxellrb/testis_singlecell/Workspaces/mtxellrb/t2t_assemblies/gene_traj_updated_clusters_new/human_ref/normtotal_logtransform/posterior_predictions_{num_splines}_Y.tsv')
posterior_estimates_concat_all.append(f'/home/mtxellrb/testis_singlecell/Workspaces/mtxellrb/t2t_assemblies/gene_traj_updated_clusters_new/human_ref/normtotal_logtransform/posterior_estimates_beta_all_{num_splines}_X.tsv')
posterior_estimates_concat_all.append(f'/home/mtxellrb/testis_singlecell/Workspaces/mtxellrb/t2t_assemblies/gene_traj_updated_clusters_new/human_ref/normtotal_logtransform/posterior_estimates_beta_all_{num_splines}_Y.tsv')

posterior_pred_concat = f'/home/mtxellrb/testis_singlecell/Workspaces/mtxellrb/t2t_assemblies/gene_traj_updated_clusters_new/human_ref/normtotal_logtransform/posterior_predictions_{num_splines}.tsv'
posterior_estimates_concat = f'/home/mtxellrb/testis_singlecell/Workspaces/mtxellrb/t2t_assemblies/gene_traj_updated_clusters_new/human_ref/normtotal_logtransform/posterior_estimates_beta_all_{num_splines}.tsv'

gwf.target_from_template(f'concat_post_pred_all',
    concat_files(out_files_concat_all," ".join(out_files_concat_all),posterior_pred_concat))

gwf.target_from_template(f'concat_post_estimates_all',
    concat_files(posterior_estimates_concat_all," ".join(posterior_estimates_concat_all),posterior_estimates_concat))
