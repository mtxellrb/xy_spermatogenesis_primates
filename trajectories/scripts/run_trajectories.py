import sys
from templates_trajectories import *

in_file = sys.argv[1]
out_path = sys.argv[2]
gene = sys.argv[3]
num_knots = int(sys.argv[4])
num_splines = int(sys.argv[5])
n_samples = 1000
n_tune = 1000
random_seed = 5775

df = pd.read_csv(in_file,sep="\t")
df_exp = get_df_exp(df,gene)
df_exp_simpl = df_exp[["pseudotime"]].drop_duplicates()
# get splines
Bg = get_splines(num_splines,df_exp)
# get expression matrix
d_mat = get_exp_mat(df_exp)
# get spline model
spline_model = get_spline_model(df_exp,Bg,d_mat)
# run spline model
idata = run_spline_model(spline_model,n_samples,n_tune,random_seed)
# get posterior predictions
species = np.unique(df_exp["species"])
df_pred = get_post_pred(idata,gene,species,df_exp_simpl)
# get posterior estimates for species-specific beta
df_beta = get_post_est(idata,gene,Bg,species)

# write ouputs
df_pred.to_csv(f'{out_path}posterior_predictions_{num_splines}_{gene}.tsv',sep="\t",index=False)
df_beta.to_csv(f'{out_path}posterior_estimates_beta_all_{num_splines}_{gene}.tsv',sep="\t",index=False)