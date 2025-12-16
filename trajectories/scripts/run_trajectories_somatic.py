import sys
from templates_trajectories_somatic import *

in_file = sys.argv[1]
out_path = sys.argv[2]
gene = sys.argv[3]
cluster = sys.argv[4]
n_samples = 1000
n_tune = 1000
random_seed = 5775

df = pd.read_csv(in_file,sep="\t")
# get mean expression over expression bins
df_exp = get_df_exp(df,cluster,gene)
# get spline model
spline_model = get_model(df_exp,gene)
# run spline model
idata = run_model(spline_model,n_samples,n_tune,random_seed)
# get posterior predictions
species = np.unique(df_exp["species"])
df_pred = get_post_pred(idata,gene,species)

# write ouputs
df_pred.to_csv(f'{out_path}posterior_predictions_{gene}_{cluster}.tsv',sep="\t",index=False)