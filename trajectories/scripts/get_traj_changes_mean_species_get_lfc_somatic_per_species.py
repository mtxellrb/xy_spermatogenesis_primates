import numpy as np 
import pandas as pd
import sys
import scanpy as sc

df_traj_sertoli = pd.read_csv(sys.argv[1],sep="\t")
df_traj_sertoli = df_traj_sertoli[df_traj_sertoli["gene"]==sys.argv[4]].copy()
df_traj_sertoli["pred_all"] = df_traj_sertoli["pred_joint"] - df_traj_sertoli["pred_species"]

df_traj_spt_cells = pd.read_csv(sys.argv[2],sep="\t")
df_traj_spt_cells = df_traj_spt_cells[df_traj_spt_cells["gene"]==sys.argv[4]].copy()

df_traj = pd.DataFrame()

for gene in np.unique(df_traj_sertoli["gene"]):
    joint_clst_sp = {}
    joint_sps_sp = {}
    df_pred_flt_clst_gene = df_traj_sertoli[df_traj_sertoli["gene"]==gene].copy()
    for sps in np.unique(df_pred_flt_clst_gene["species"]):
        d_sps_gene = df_pred_flt_clst_gene[df_pred_flt_clst_gene["species"]==sps].copy()
        d_sps_gene_comp = df_traj_spt_cells[df_traj_spt_cells["species"]==sps].copy()
        lfc_comp = np.mean(d_sps_gene["pred_joint"]) - np.mean(d_sps_gene_comp["pred_joint"])
        lfc_sps = np.mean(d_sps_gene["pred_species"]) - np.mean(d_sps_gene["pred_all"])
        if lfc_comp > 0 and np.array(d_sps_gene["pred_joint.low_hdi"]) > 0: 
            joint_clst_sp[sps] = True
            if np.mean(d_sps_gene["pred_species"]) > 0 and lfc_sps > 0:
                joint_sps_sp[sps] = True
    for sps,exp in joint_clst_sp.items():
        df_traj = pd.concat([df_traj,pd.DataFrame({
            "gene":[gene],
            "cluster":["Sertoli"],
            "species":[sps],
            "species_up":[sps if sps in list(joint_sps_sp.keys()) else float("nan")]
        })])

df_traj.to_csv(sys.argv[3],sep="\t",index=False)
            