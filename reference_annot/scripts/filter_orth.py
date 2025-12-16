import sys
import pandas as pd

in_file = sys.argv[1]
out_file = sys.argv[2]

orth_dict_comp = {}

orthologous_genes = pd.read_csv(in_file,sep="\t",names=["sps_comp_name","sps_name","ident","len"]).drop_duplicates()

for idx,gene in enumerate(orthologous_genes["sps_comp_name"]):
    gene_sps = orthologous_genes["sps_name"].tolist()[idx]
    if not gene in list(orth_dict_comp.keys()):
        orth_dict_comp[gene] = []
    orth_dict_comp[gene].append(gene_sps)

orth_dict_ref = {}

for idx,gene in enumerate(orthologous_genes["sps_name"]):
    gene_sps = orthologous_genes["sps_comp_name"].tolist()[idx]
    if not gene in list(orth_dict_ref.keys()):
        orth_dict_ref[gene] = []
    orth_dict_ref[gene].append(gene_sps)

df_out = pd.DataFrame()

for k,values in orth_dict_comp.items():
    if len(values) == 1:
        gene = values[0]
        if gene == "ABHD12B":
            print(orth_dict_ref[gene],k)
        if len(orth_dict_ref[gene]) > 1:
            values_ref = orth_dict_ref[gene]
            for v in values_ref:
                if v == k:
                    df_out = pd.concat([df_out,pd.DataFrame({
                        "sps_comp_name":[v],
                        "sps_name":[k]
                    })])
        else:
            df_out = pd.concat([df_out,pd.DataFrame({
                "sps_comp_name":[k],
                "sps_name":values
            })])
    else:
        for v in values:
            if v == k:
                df_out = pd.concat([df_out,pd.DataFrame({
                    "sps_comp_name":[k],
                    "sps_name":[v]
                })])

df_out.to_csv(out_file,sep="\t",index=False)