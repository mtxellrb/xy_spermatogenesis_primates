import numpy as np 
import pandas as pd
import sys
import scanpy as sc

df_pred_flt_clst = pd.read_csv(sys.argv[1],sep="\t")
df_pred_flt_clst = df_pred_flt_clst[df_pred_flt_clst["gene"]==sys.argv[3]].copy()

df_traj = pd.DataFrame()

prev_clst_dict = {
    "Undifferentiated spermatogonia":["Leptotene","Zygotene","Secondary spermatocytes","Pachytene","Round spermatids","Elongated spermatids"],
    "Differentiated spermatogonia":["Undifferentiated spermatogonia"],
    "Leptotene":["Differentiated spermatogonia"],
    "Zygotene":["Leptotene"],
    "Pachytene":["Zygotene"],
    "Secondary spermatocytes":["Pachytene"],
    "Round spermatids":["Pachytene"],
    "Elongated spermatids":["Round spermatids"]
}

next_clst_dict = {
    "Undifferentiated spermatogonia":["Differentiated spermatogonia"],
    "Differentiated spermatogonia":["Leptotene"],
    "Leptotene":["Zygotene"],
    "Zygotene":["Pachytene"],
    "Pachytene":["Round spermatids"],
    "Secondary spermatocytes":["Round spermatids"],
    "Round spermatids":["Elongated spermatids"],
    "Elongated spermatids":["Leptotene","Zygotene","Secondary spermatocytes","Pachytene","Round spermatids","Elongated spermatids"]
}

comp_clst_dict = {
    "Undifferentiated spermatogonia":["Leptotene","Zygotene","Pachytene","Differentiated spermatogonia","Round spermatids","Elongated spermatids"],
    "Differentiated spermatogonia":["Undifferentiated spermatogonia"],
    "Leptotene":["Differentiated spermatogonia"],
    "Zygotene":["Leptotene"],
    "Pachytene":["Zygotene"],
    "Secondary spermatocytes":["Pachytene"],
    "Round spermatids":["Pachytene","Secondary spermatocytes"],
    "Elongated spermatids":["Round spermatids"],
}

for gene in np.unique(df_pred_flt_clst["gene"]):
    df_pred_flt_clst_gene = df_pred_flt_clst[df_pred_flt_clst["gene"]==gene].copy()
    prev_cluster = False
    for cluster in ["Undifferentiated spermatogonia","Differentiated spermatogonia","Leptotene","Zygotene","Pachytene","Secondary spermatocytes","Round spermatids","Elongated spermatids"]:
        joint_clst_sp = {}
        joint_sps_sp = {}
        for sps in np.unique(df_pred_flt_clst_gene["species"]):
            d_sps_gene = df_pred_flt_clst_gene[(df_pred_flt_clst_gene["species"]==sps) & (df_pred_flt_clst_gene["cluster"]==cluster)].copy()
            lfc_sps = np.mean(d_sps_gene["pred_species"]) - np.mean(d_sps_gene["pred_all"])
            comp_clusters = comp_clst_dict[cluster]
            d_sps_gene_comp = df_pred_flt_clst_gene[(df_pred_flt_clst_gene["species"]==sps) & (df_pred_flt_clst_gene["cluster"].isin(comp_clusters))].copy()
            lfc_comp = np.mean(d_sps_gene["pred_joint"]) - np.mean(d_sps_gene_comp["pred_joint"])
            next_cluster = next_clst_dict[cluster]  
            d_sps_gene_next= df_pred_flt_clst_gene[(df_pred_flt_clst_gene["species"]==sps) & (df_pred_flt_clst_gene["cluster"].isin(next_cluster))].copy()
            lfc_next = np.mean(d_sps_gene_next["pred_joint"]) - np.mean(d_sps_gene["pred_joint"])
            print(np.mean(d_sps_gene["pred_joint.low_hdi"]),lfc_comp,cluster,sps,np.mean(d_sps_gene["pred_joint"]),lfc_next)
            if np.mean(d_sps_gene["pred_joint.low_hdi"]) > 0 and lfc_comp > 0:
                joint_clst_sp[sps] = True
            if np.mean(d_sps_gene["pred_species"]) > 0 and lfc_sps > 0:
                joint_sps_sp[sps] = True
        for species,exp in joint_clst_sp.items():
            df_traj = pd.concat([df_traj,pd.DataFrame({
                "gene":[gene],
                "cluster":[cluster],
                "species":[species],
                "species_up":[species if species in list(joint_sps_sp.keys()) else float("nan")]
            })])

df_traj.to_csv(sys.argv[2],sep="\t",index=False)
            