import scanpy as sc
import numpy as np
import pandas as pd
import seaborn as sns
import pymc as pm
import arviz as az
import matplotlib.pyplot as plt
from patsy import dmatrix


# Optimize: use a dataframe instead (less memory for reading). Make a unique dataframe for all genes and iterate over that.

def get_df_exp(df,gene):
    df_exp = pd.DataFrame()
    for sps in np.unique(df["SPECIES"]):
        d_sps = df[df["SPECIES"]==sps].copy()
        for knot in np.unique(df["knot_group"]):
            d_knot = d_sps[d_sps["knot_group"]==knot].copy()
            df_exp = pd.concat([df_exp,pd.DataFrame({
                    "exp":np.mean(d_knot[gene]),
                    "pseudotime":[knot],
                    "species":[sps],
                    "n_obs":[len(d_knot)],
                    "gene":[gene]
                })])
    return df_exp

def get_splines(num_splines,df_exp):
    spline_list = np.linspace(0.05, 0.8, num_splines)
    df_exp_simpl = df_exp[["pseudotime"]].drop_duplicates()
    Bg = dmatrix(
        "bs(pseudotime, knots=knots, degree=3, include_intercept=False) - 1",
        {"pseudotime": df_exp_simpl["pseudotime"], "knots": spline_list[1:-1]},
    )
    return Bg

def get_exp_mat(df_exp):
    mat_dict = {}
    for sps in np.unique(df_exp["species"]):
        d_sps = df_exp[df_exp["species"]==sps].copy()
        mat_dict[sps] = d_sps["exp"]
    d_mat = pd.DataFrame(mat_dict)
    return d_mat

def get_spline_model(df_exp,Bg,d_mat):
    n_species = len(np.unique(df_exp["species"]))
    species_idx = np.arange(n_species)
    with pm.Model() as spline_model:
        a = pm.Normal("a", 0, 1)
        ßg = pm.Normal("ßg", mu=0, sigma=1, shape=(Bg.shape[1],1))
        µg = pm.Deterministic("μg", a + pm.math.dot(Bg, ßg))
        ßi = pm.Normal("ßi", mu=0, sigma=1, shape=(Bg.shape[1], n_species))
        µi = pm.Deterministic("µi", pm.math.dot(Bg, ßi))
        sigma = pm.Exponential("sigma", 1)
        µ = pm.Deterministic("µ",μg+μi[:,species_idx])
        D = pm.Normal("D", mu=µ, sigma=sigma, observed=np.asarray(d_mat))
    return spline_model

def run_spline_model(spline_model,n_samples,n_tune,random_seed):
    with spline_model:
        idata = pm.sample_prior_predictive()
        idata.extend(pm.sample(draws=n_samples, tune=n_tune, random_seed=random_seed, chains=4,nuts={"target_accept":0.95}, return_inferencedata=True, idata_kwargs={"log_likelihood": True}))
        pm.sample_posterior_predictive(idata, extend_inferencedata=True)
    #print(az.plot_trace(idata, var_names=['ßi','ßg'], compact=True))
    return idata

def get_post_pred(idata,gene,species,df_exp_simpl):
    df_pred = pd.DataFrame()
    for idx,sps in enumerate(species):
        posterior_joint = np.array(idata.posterior["µ"][:,:,:,idx])
        posterior_all = np.array(idata.posterior["μg"][:,:,:,0])
        posterior_species = np.array(idata.posterior["µi"][:,:,:,idx])
        df_pred = pd.concat([df_pred,pd.DataFrame({
            "pred_joint":np.mean(posterior_joint,axis=(0,1)),
            "pred_joint.low_hdi": az.hdi(posterior_joint,hdi_prob=0.95).T[0],
            "pred_joint.upp_hdi": az.hdi(posterior_joint,hdi_prob=0.95).T[1],
            "pred_joint.low_hdi_89": az.hdi(posterior_joint,hdi_prob=0.89).T[0],
            "pred_joint.upp_hdi_89": az.hdi(posterior_joint,hdi_prob=0.89).T[1],
            "pred_species":np.mean(posterior_species,axis=(0,1)),
            "pred_species.low_hdi": az.hdi(posterior_species,hdi_prob=0.95).T[0],
            "pred_species.upp_hdi": az.hdi(posterior_species,hdi_prob=0.95).T[1],
            "pred_species.low_hdi_89": az.hdi(posterior_species,hdi_prob=0.89).T[0],
            "pred_species.upp_hdi_89": az.hdi(posterior_species,hdi_prob=0.89).T[1],
            "pred_all":np.mean(posterior_all,axis=(0,1)),
            "pred_all.low_hdi": az.hdi(posterior_all,hdi_prob=0.95).T[0],
            "pred_all.upp_hdi": az.hdi(posterior_all,hdi_prob=0.95).T[1],
            "pred_all.low_hdi_89": az.hdi(posterior_all,hdi_prob=0.89).T[0],
            "pred_all.upp_hdi_89": az.hdi(posterior_all,hdi_prob=0.89).T[1],
            "pseudotime":df_exp_simpl["pseudotime"].tolist(),
            "species":[sps]*len(df_exp_simpl["pseudotime"].tolist()),
            "gene":[gene]*len(df_exp_simpl["pseudotime"].tolist())
        })])
    return df_pred

def get_post_est(idata,gene,Bg,species):
    df_beta = pd.DataFrame()
    for idx,sps in enumerate(species):
        posterior_beta_species = np.array(idata.posterior["ßi"][:,:,:,idx])
        posterior_beta_all = np.array(idata.posterior["ßg"][:,:,:,0])
        df_beta = pd.concat([df_beta,pd.DataFrame({
            "posterior_beta_species":np.mean(posterior_beta_species,axis=(0,1)),
            "posterior_beta_species.low_hdi": az.hdi(posterior_beta_species,hdi_prob=0.95).T[0],
            "posterior_beta_species.upp_hdi": az.hdi(posterior_beta_species,hdi_prob=0.95).T[1],
            "posterior_beta_all":np.mean(posterior_beta_all,axis=(0,1)),
            "posterior_beta_all.low_hdi": az.hdi(posterior_beta_all,hdi_prob=0.95).T[0],
            "posterior_beta_all.upp_hdi": az.hdi(posterior_beta_all,hdi_prob=0.95).T[1],
            "splines":np.arange(Bg.shape[1]),
            "species":[sps]*Bg.shape[1],
            "gene":[gene]*Bg.shape[1]
        })])
    return df_beta