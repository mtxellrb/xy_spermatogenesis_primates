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

def get_trajectories(in_file,out_path,gene,cell_class):
    inputs = {'in_file': in_file}
    outputs = {'output_files': [f'{out_path}posterior_predictions_{gene}_{cell_class}.tsv']}
    options = {"account":"primatescrna","memory":"4g","walltime":"00:30:00"}
    spec = f''' 
		python /home/mtxellrb/testis_singlecell/Workspaces/mtxellrb/t2t_assemblies/backup/scripts/run_trajectories_somatic.py {inputs['in_file']} {out_path} {gene} {cell_class}'''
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


# cat_many_headers {in_files} > {outputs['out_file']}

######################################################################################
#D.CODE
###################################################################################### 

path_adata = f'/home/mtxellrb/testis_singlecell/Workspaces/mtxellrb/t2t_assemblies/adata_orth_chimp_bon_mac_lncrna/human_ref/sctransform_cluster/'

for cell_class in ["Leydig","Sertoli"]:

    out_files_concat_all = []
    out_files_concat_x = []
    out_files_concat_y = []

    # X genes

    in_file = f"{path_adata}adata_df_x_somatic.tsv"
    df_genes = pd.read_csv(f"{path_adata}x_genes.tsv",sep="\t")

    for gene in df_genes["gene"]:
        
        out_path = f'/home/mtxellrb/testis_singlecell/Workspaces/mtxellrb/t2t_assemblies/gene_traj_updated_somatic_new/human_ref/normtotal_logtransform/{gene}/'
        if not os.path.exists(out_path):
            os.makedirs(out_path)

        #gwf.target_from_template(f'get_trajectories_{gene}_{cell_class}',
        #    get_trajectories(in_file,out_path,gene,cell_class))

        out_files_concat_x.append(f'{out_path}posterior_predictions_{gene}_{cell_class}.tsv')

    posterior_pred_concat = f'/home/mtxellrb/testis_singlecell/Workspaces/mtxellrb/t2t_assemblies/gene_traj_updated_somatic_new/human_ref/normtotal_logtransform/posterior_predictions_{cell_class}_X.tsv'
    out_files_concat_all.append(posterior_pred_concat)

    #gwf.target_from_template(f'concat_post_pred_x_{cell_class}',
    #    concat_files(out_files_concat_x," ".join(out_files_concat_x),posterior_pred_concat))

    # Y genes

    in_file = f"{path_adata}adata_df_y_somatic.tsv"
    df_genes = pd.read_csv(f"{path_adata}y_genes.tsv",sep="\t")

    for gene in df_genes["gene"]:
        
        out_path = f'/home/mtxellrb/testis_singlecell/Workspaces/mtxellrb/t2t_assemblies/gene_traj_updated_somatic_new/human_ref/normtotal_logtransform/{gene}/'
        if not os.path.exists(out_path):
            os.makedirs(out_path)

        #gwf.target_from_template(f'get_trajectories_{gene}_{cell_class}',
        #    get_trajectories(in_file,out_path,gene,cell_class))

        out_files_concat_y.append(f'{out_path}posterior_predictions_{gene}_{cell_class}.tsv')
    
    posterior_pred_concat = f'/home/mtxellrb/testis_singlecell/Workspaces/mtxellrb/t2t_assemblies/gene_traj_updated_somatic_new/human_ref/normtotal_logtransform/posterior_predictions_{cell_class}_Y.tsv'
    out_files_concat_all.append(posterior_pred_concat)

    #gwf.target_from_template(f'concat_post_pred_y_{cell_class}',
    #    concat_files(out_files_concat_y," ".join(out_files_concat_y),posterior_pred_concat))

    # Aut genes

    
    in_file = f"{path_adata}adata_df_aut_somatic.tsv"
    df_genes = pd.read_csv(f"{path_adata}aut_genes.tsv",sep="\t")

    index = 0
    idx_name = 0

    out_files_concat_aut = []

    for gene in df_genes["gene"]:

        out_path = f'/home/mtxellrb/testis_singlecell/Workspaces/mtxellrb/t2t_assemblies/gene_traj_updated_somatic_new/human_ref/normtotal_logtransform/{gene}/'
        if not os.path.exists(out_path):
            os.makedirs(out_path)

        num_knots = 100
        num_splines = 7

        #gwf.target_from_template(f'get_trajectories_{gene}_{cell_class}',
        #    get_trajectories(in_file,out_path,gene,cell_class))

        out_files_concat_aut.append(f'{out_path}posterior_predictions_{gene}_{cell_class}.tsv')

        index += 1
        idx_name += 1

        if index == 100:

            posterior_pred_concat = f'/home/mtxellrb/testis_singlecell/Workspaces/mtxellrb/t2t_assemblies/gene_traj_updated_somatic_new/human_ref/normtotal_logtransform/posterior_predictions_{cell_class}_aut_{idx_name}.tsv'
            out_files_concat_all.append(posterior_pred_concat)

            #gwf.target_from_template(f'concat_post_pred_aut_{idx_name}_{cell_class}',
            #    concat_files(out_files_concat_aut," ".join(out_files_concat_aut),posterior_pred_concat))

            index = 0
            out_files_concat_aut = []

    
    posterior_pred_concat = f'/home/mtxellrb/testis_singlecell/Workspaces/mtxellrb/t2t_assemblies/gene_traj_updated_somatic_new/human_ref/normtotal_logtransform/posterior_predictions_{cell_class}.tsv'

    gwf.target_from_template(f'concat_post_pred_all_{cell_class}',
        concat_files(out_files_concat_all," ".join(out_files_concat_all),posterior_pred_concat))

    