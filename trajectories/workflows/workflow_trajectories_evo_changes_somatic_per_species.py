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

def get_traj_changes_upregulation(in_file_1,in_file_2,out_file,gene):
    inputs = {'in_file_1': in_file_1, 'in_file_2': in_file_2}
    outputs = {'out_file': out_file}
    options = {"account":"primatescrna","memory":"10g","walltime":"00:10:00"}
    spec = f''' 
		python /home/mtxellrb/testis_singlecell/Workspaces/mtxellrb/t2t_assemblies/backup/scripts/get_traj_changes_mean_species_get_lfc_somatic_per_species.py {inputs['in_file_1']} {inputs['in_file_2']} {outputs['out_file']} {gene}'''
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
out_files_concat_y = []

for cell_type in ["Leydig","Sertoli"]:

    in_file_1 = f"/home/mtxellrb/testis_singlecell/Workspaces/mtxellrb/t2t_assemblies/gene_traj_updated_somatic_new/human_ref/normtotal_logtransform/posterior_predictions_{cell_type}.tsv"
    in_file_2 = "/home/mtxellrb/testis_singlecell/Workspaces/mtxellrb/t2t_assemblies/gene_traj_updated_clusters_new/human_ref/normtotal_logtransform/posterior_predictions_7_clst.tsv"

    # X genes

    df_genes = pd.read_csv(f"{path_adata}x_genes.tsv",sep="\t")

    for gene in df_genes["gene"]:

        out_path = f'/home/mtxellrb/testis_singlecell/Workspaces/mtxellrb/t2t_assemblies/gene_traj_updated_somatic_per_species_new/human_ref/normtotal_logtransform/{gene}/'
        if not os.path.exists(out_path):
            os.makedirs(out_path)

        out_file = f'{out_path}{gene}_traj_changes_cluster_{cell_type}.tsv'

        gwf.target_from_template(f'get_traj_changes_somatic_{gene}_{cell_type}',
            get_traj_changes_upregulation(in_file_1,in_file_2,out_file,gene))

        out_files_concat_x.append(out_file)

    posterior_pred_concat = f'/home/mtxellrb/testis_singlecell/Workspaces/mtxellrb/t2t_assemblies/gene_traj_updated_somatic_per_species_new/human_ref/normtotal_logtransform/predictions_clst_7_changes_cluster_per_species_X_{cell_type}.tsv'

    gwf.target_from_template(f'concat_post_pred_upregulation_x',
        concat_files(out_files_concat_x," ".join(out_files_concat_x),posterior_pred_concat))


    # Y genes

    df_genes = pd.read_csv(f"{path_adata}y_genes.tsv",sep="\t")

    for gene in df_genes["gene"]:

        out_path = f'/home/mtxellrb/testis_singlecell/Workspaces/mtxellrb/t2t_assemblies/gene_traj_updated_somatic_per_species_new/human_ref/normtotal_logtransform/{gene}/'
        if not os.path.exists(out_path):
            os.makedirs(out_path)

        out_file = f'{out_path}{gene}_traj_changes_cluster_{cell_type}.tsv'

        gwf.target_from_template(f'get_traj_changes_somatic_{gene}_{cell_type}',
            get_traj_changes_upregulation(in_file_1,in_file_2,out_file,gene))

        out_files_concat_y.append(out_file)

    posterior_pred_concat = f'/home/mtxellrb/testis_singlecell/Workspaces/mtxellrb/t2t_assemblies/gene_traj_updated_somatic_per_species_new/human_ref/normtotal_logtransform/predictions_clst_7_changes_cluster_per_species_Y_{cell_type}.tsv'

    gwf.target_from_template(f'concat_post_pred_upregulation_y',
        concat_files(out_files_concat_y," ".join(out_files_concat_y),posterior_pred_concat))

    # Aut genes

    df_genes = pd.read_csv(f"{path_adata}aut_genes.tsv",sep="\t")

    index = 0
    idx_name = 0

    out_files_concat_all = []
    out_files_concat_aut = []

    for gene in df_genes["gene"]:

        out_path = f'/home/mtxellrb/testis_singlecell/Workspaces/mtxellrb/t2t_assemblies/gene_traj_updated_somatic_per_species_new/human_ref/normtotal_logtransform/{gene}/'
        if not os.path.exists(out_path):
            os.makedirs(out_path)

        out_file = f'{out_path}{gene}_traj_changes_cluster_{cell_type}.tsv'

        gwf.target_from_template(f'get_traj_changes_somatic_{gene}_{cell_type}',
            get_traj_changes_upregulation(in_file_1,in_file_2,out_file,gene))

        out_files_concat_aut.append(out_file)

        index += 1
        idx_name += 1

        if index == 100:

            posterior_pred_concat = f'/home/mtxellrb/testis_singlecell/Workspaces/mtxellrb/t2t_assemblies/gene_traj_updated_somatic_per_species_new/human_ref/normtotal_logtransform/predictions_clst_7_changes_cluster_{idx_name}_{cell_type}.tsv'
            out_files_concat_all.append(posterior_pred_concat)

            gwf.target_from_template(f'get_traj_changes_{idx_name}_{cell_type}',
                concat_files(out_files_concat_aut," ".join(out_files_concat_aut),posterior_pred_concat))

            index = 0
            out_files_concat_aut = []

    out_files_concat_all.append(f'/home/mtxellrb/testis_singlecell/Workspaces/mtxellrb/t2t_assemblies/gene_traj_updated_somatic_per_species_new/human_ref/normtotal_logtransform/predictions_clst_7_changes_cluster_per_species_X_{cell_type}.tsv')
    out_files_concat_all.append(f'/home/mtxellrb/testis_singlecell/Workspaces/mtxellrb/t2t_assemblies/gene_traj_updated_somatic_per_species_new/human_ref/normtotal_logtransform/predictions_clst_7_changes_cluster_per_species_Y_{cell_type}.tsv')

    traj_changes_concat = f'/home/mtxellrb/testis_singlecell/Workspaces/mtxellrb/t2t_assemblies/gene_traj_updated_somatic_per_species_new/human_ref/normtotal_logtransform/predictions_clst_7_changes_cluster_{cell_type}_per_species.tsv'

    gwf.target_from_template(f'concat_post_pred_upregulation',
        concat_files(out_files_concat_all," ".join(out_files_concat_all),traj_changes_concat))