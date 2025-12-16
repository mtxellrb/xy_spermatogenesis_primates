import scanpy as sc
import numpy as np
import pandas as pd
import seaborn as sns
import pymc as pm
import arviz as az
import matplotlib.pyplot as plt
from patsy import dmatrix

def get_df_exp(df,cluster,gene):
    df_exp = df[df["cluster"]==cluster][[gene,"SPECIES"]].rename(columns={"SPECIES":"species"}).copy()
    return df_exp

def get_model(df_exp,gene):
    species_idx,species = pd.factorize(df_exp["species"])
    n_species = len(species)
    with pm.Model() as model:
        μg = pm.Normal("μg", 0, 1)
        μi = pm.Normal("μi", 0, 1, shape=(n_species))
        sigma = pm.Exponential("sigma", 1)
        µ = pm.Deterministic("µ",μg+μi[species_idx])
        D = pm.Normal("D", mu=µ, sigma=sigma, observed=np.array(df_exp[gene]))
    return model

def run_model(model,n_samples,n_tune,random_seed):
    with model:
        idata = pm.sample_prior_predictive()
        idata.extend(pm.sample(draws=n_samples, tune=n_tune, random_seed=random_seed, chains=4,nuts={"target_accept":0.99}, return_inferencedata=True, idata_kwargs={"log_likelihood": True}))
        pm.sample_posterior_predictive(idata, extend_inferencedata=True)
    return idata

def get_post_pred(idata,gene,species):
    df_pred = pd.DataFrame({
            "pred_species":np.mean(np.array(idata.posterior.µi[:,:]),axis=(0,1)),
            "pred_species.low_hdi": az.hdi(np.array(idata.posterior.µi[:,:]),hdi_prob=0.95).T[0],
            "pred_species.upp_hdi": az.hdi(np.array(idata.posterior.µi[:,:]),hdi_prob=0.95).T[1],
            "pred_joint":np.mean(np.array(idata.posterior.µg + idata.posterior.µi[:,:]),axis=(0,1)),
            "pred_joint.low_hdi": az.hdi(np.array(idata.posterior.µg + idata.posterior.µi[:,:]),hdi_prob=0.95).T[0],
            "pred_joint.upp_hdi": az.hdi(np.array(idata.posterior.µg + idata.posterior.µi[:,:]),hdi_prob=0.95).T[1],
            "species":species,
            "gene":[gene]*len(species)
        })
    return df_pred
