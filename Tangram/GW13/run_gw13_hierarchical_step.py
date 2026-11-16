#!/usr/bin/env python3
"""Reproducible age-matched GW13 Tangram hierarchical mapping."""
import argparse, json, traceback
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
import scanpy as sc
import tangram as tg

BASE = Path('/home/cyf/LGE_review/ST')
L1, L2 = 'L1_annotation_0901', 'L2_annotation_0901'
SAMPLE, AGE = 'GW13', 'GW13'
P = argparse.ArgumentParser()
P.add_argument('--task', required=True, choices=['stage1_parent','stage2_progenitor_RGC_IPC','stage2_neuron_LGE_MGE_CGE','stage3_LGE_MSN_IN'])
P.add_argument('--genes', required=True)
P.add_argument('--outdir', required=True)
P.add_argument('--spot-list')
P.add_argument('--gpu', type=int, default=1)
P.add_argument('--lambda-g1', type=float)
P.add_argument('--lambda-r', type=float)
A = P.parse_args()

TASKS = {
 'stage1_parent': (['Progenitor','Neuron','Others'], .25, .01, 'uniform', 1.0),
 'stage2_progenitor_RGC_IPC': (['RGC','IPC'], .25, .034, 'rna_count_based', 0.0),
 'stage2_neuron_LGE_MGE_CGE': (['LGE','MGE','CGE'], 1.0, .025, 'rna_count_based', 0.0),
 'stage3_LGE_MSN_IN': (['MSN','IN'], 1.0, .04, 'rna_count_based', 0.0),
}
classes, lambda_g1, lambda_r, prior, lambda_d = TASKS[A.task]
if A.lambda_g1 is not None: lambda_g1=A.lambda_g1
if A.lambda_r is not None: lambda_r=A.lambda_r
out = Path(A.outdir); out.mkdir(parents=True, exist_ok=True)
status_path = out / 'status.json'
params = {'state':'running','sample':SAMPLE,'reference_age':AGE,'task':A.task,'mode':'clusters',
          'gene_list':A.genes,'spot_list':A.spot_list,'gpu':A.gpu,'density_prior':prior,
          'scale':True,'lambda_d_requested':lambda_d,'lambda_g1':lambda_g1,'lambda_g2':0,
          'lambda_r':lambda_r,'lambda_count':1,'lambda_f_reg':1,'epochs':1000,'seed':20260922}
status_path.write_text(json.dumps(params,indent=2))
try:
    l1ref = ad.read_h5ad(BASE/'h5ad'/'L1_annotation_0901.h5ad')
    age1 = l1ref.obs['gw'].astype(str).to_numpy()
    l1 = l1ref.obs[L1].astype(str).to_numpy()
    if A.task == 'stage1_parent':
        ref=l1ref
        labels=np.where(l1=='Progenitor','Progenitor',np.where(np.isin(l1,['LGE','MGE','CGE']),'Neuron','Others'))
        keep=age1==AGE
    elif A.task == 'stage2_neuron_LGE_MGE_CGE':
        ref=l1ref; labels=l1
        keep=(age1==AGE)&np.isin(labels,classes)
    else:
        ref=ad.read_h5ad(BASE/'h5ad'/'L2_annotation_0901.h5ad')
        age2=ref.obs['gw'].astype(str).to_numpy(); l12=ref.obs[L1].astype(str).to_numpy(); labels2=ref.obs[L2].astype(str).to_numpy()
        labels=labels2
        if A.task=='stage2_progenitor_RGC_IPC': keep=(age2==AGE)&(l12=='Progenitor')&np.isin(labels,classes)
        else: keep=(age2==AGE)&(l12=='LGE')&np.isin(labels,classes)
    ref=ref[keep].copy()
    ref.obs['_tangram_group']=pd.Categorical(np.asarray(labels)[keep],categories=classes)
    spatial=ad.read_h5ad(BASE/'h5ad'/'GW13_visiumhd_bin8.h5ad')
    if A.spot_list:
        allowed=set(pd.read_csv(A.spot_list,dtype={'spot':str})['spot'].astype(str))
        take=spatial.obs_names.astype(str).isin(allowed)
        if int(take.sum())!=len(allowed): raise ValueError(f'Gate mismatch: found {int(take.sum())}, expected {len(allowed)} unique spots')
        spatial=spatial[take].copy()
    genes=[g for g in Path(A.genes).read_text().splitlines() if g in ref.var_names and g in spatial.var_names]
    if len(genes)<100: raise ValueError(f'Only {len(genes)} shared genes')
    ref=ref[:,genes].copy(); spatial=spatial[:,genes].copy()
    sc.pp.normalize_total(ref,target_sum=1e4); sc.pp.log1p(ref)
    sc.pp.normalize_total(spatial,target_sum=1e4); sc.pp.log1p(spatial)
    tg.pp_adatas(ref,spatial,genes=genes)
    mapping=tg.map_cells_to_space(ref,spatial,mode='clusters',cluster_label='_tangram_group',
        density_prior=prior,device=f'cuda:{A.gpu}',num_epochs=1000,learning_rate=.1,
        random_state=20260922,verbose=True,scale=True,lambda_d=lambda_d,lambda_g1=lambda_g1,
        lambda_g2=0,lambda_r=lambda_r,lambda_count=1,lambda_f_reg=1)
    groups=mapping.obs['_tangram_group'].astype(str).tolist()
    raw=pd.DataFrame(np.asarray(mapping.X).T,index=spatial.obs_names,columns=groups)
    scores=raw.div(raw.sum(axis=1).replace(0,np.nan),axis=0).fillna(0)
    top=scores.idxmax(axis=1); vals=scores.to_numpy()
    second=np.partition(vals,-2,axis=1)[:,-2] if vals.shape[1]>1 else np.zeros(len(vals))
    scores.to_csv(out/'scores_normalized.csv')
    pd.DataFrame({'spot':scores.index.astype(str),'label':top.to_numpy(),'top_score':scores.max(axis=1).to_numpy(),'margin':scores.max(axis=1).to_numpy()-second}).to_csv(out/'top1_labels.csv',index=False)
    ref_frac=ref.obs['_tangram_group'].astype(str).value_counts(normalize=True).reindex(classes,fill_value=0)
    soft=scores.mean(axis=0).reindex(classes,fill_value=0); top_frac=top.value_counts(normalize=True).reindex(classes,fill_value=0)
    top_n=top.value_counts().reindex(classes,fill_value=0)
    pd.DataFrame({'reference_fraction':ref_frac,'soft_fraction':soft,'top1_fraction':top_frac,'top1_spots':top_n}).to_csv(out/'composition.csv')
    params.update({'state':'complete','reference':'L1_annotation_0901.h5ad' if A.task in ['stage1_parent','stage2_neuron_LGE_MGE_CGE'] else 'L2_annotation_0901.h5ad',
        'reference_cells':int(ref.n_obs),'reference_cells_by_class':ref.obs['_tangram_group'].astype(str).value_counts().to_dict(),
        'spots':int(spatial.n_obs),'training_genes':len(genes),'lambda_d_effective':1 if prior and lambda_d==0 else lambda_d})
    status_path.write_text(json.dumps(params,indent=2))
except Exception as exc:
    params.update({'state':'failed','error':str(exc),'traceback':traceback.format_exc()})
    status_path.write_text(json.dumps(params,indent=2)); raise
