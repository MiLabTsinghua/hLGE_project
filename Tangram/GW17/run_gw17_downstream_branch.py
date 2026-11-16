#!/usr/bin/env python3
"""Run a branch-specific GW17 Tangram mapping on an explicit inherited spot set."""
import argparse
import json
import traceback
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
import scanpy as sc
import tangram as tg

BASE = Path('/home/cyf/LGE_review/ST')
L1 = 'L1_annotation_0901'
L2 = 'L2_annotation_0901'
p = argparse.ArgumentParser()
p.add_argument('--task', required=True, choices=['stage2_progenitor_RGC_IPC', 'stage2_neuron_LGE_MGE_CGE', 'stage3_LGE_MSN_IN'])
p.add_argument('--spot-list', required=True, help='CSV with a spot column defining the inherited parent gate')
p.add_argument('--genes', required=True)
p.add_argument('--outdir', required=True)
p.add_argument('--gpu', type=int, default=1)
p.add_argument('--lambda-g1', type=float, default=1.0)
p.add_argument('--lambda-g2', type=float, default=0.0)
p.add_argument('--lambda-r', type=float, default=0.0)
p.add_argument('--lambda-d', type=float, default=0.0)
p.add_argument('--density-prior', choices=['uniform', 'rna_count_based'], default='rna_count_based')
a = p.parse_args()

out = Path(a.outdir); out.mkdir(parents=True, exist_ok=True)
status_path = out / 'status.json'
params = {
    'state': 'running', 'sample': 'GW17', 'reference_age': 'GW18', 'task': a.task,
    'mode': 'clusters', 'spot_list': a.spot_list, 'gene_list': a.genes, 'gpu': a.gpu,
    'density_prior': a.density_prior, 'scale': True, 'lambda_d_requested': a.lambda_d,
    'lambda_g1': a.lambda_g1, 'lambda_g2': a.lambda_g2, 'lambda_r': a.lambda_r,
    'lambda_count': 1.0, 'lambda_f_reg': 1.0, 'epochs': 1000, 'seed': 20260922,
}
status_path.write_text(json.dumps(params, indent=2))
try:
    l1ref = ad.read_h5ad(BASE / 'h5ad' / 'L1_annotation_0901.h5ad')
    age = l1ref.obs['gw'].astype(str).to_numpy()
    l1 = l1ref.obs[L1].astype(str).to_numpy()
    if a.task == 'stage2_progenitor_RGC_IPC':
        ref = ad.read_h5ad(BASE / 'h5ad' / 'L2_annotation_0901.h5ad')
        age = ref.obs['gw'].astype(str).to_numpy(); l1 = ref.obs[L1].astype(str).to_numpy()
        labels = ref.obs[L2].astype(str).to_numpy()
        keep = (age == 'GW18') & (l1 == 'Progenitor') & np.isin(labels, ['RGC', 'IPC'])
        classes = ['RGC', 'IPC']
    elif a.task == 'stage2_neuron_LGE_MGE_CGE':
        ref = l1ref
        labels = l1
        keep = (age == 'GW18') & np.isin(labels, ['LGE', 'MGE', 'CGE'])
        classes = ['LGE', 'MGE', 'CGE']
    else:
        ref = ad.read_h5ad(BASE / 'h5ad' / 'L2_annotation_0901.h5ad')
        age = ref.obs['gw'].astype(str).to_numpy(); l1 = ref.obs[L1].astype(str).to_numpy()
        labels = ref.obs[L2].astype(str).to_numpy()
        keep = (age == 'GW18') & (l1 == 'LGE') & np.isin(labels, ['MSN', 'IN'])
        classes = ['MSN', 'IN']
    ref = ref[keep].copy()
    ref.obs['_tangram_group'] = pd.Categorical(labels[keep], categories=classes)

    allowed = set(pd.read_csv(a.spot_list, dtype={'spot': str})['spot'].astype(str))
    spatial = ad.read_h5ad(BASE / 'h5ad' / 'GW17_visiumhd_bin8.h5ad')
    take = spatial.obs_names.astype(str).isin(allowed)
    if int(take.sum()) != len(allowed):
        raise ValueError(f'Spot gate mismatch: found {int(take.sum())}, list has {len(allowed)} unique IDs')
    spatial = spatial[take].copy()
    genes = [g for g in Path(a.genes).read_text().splitlines()
             if g in ref.var_names and g in spatial.var_names]
    if len(genes) < 100:
        raise ValueError(f'Only {len(genes)} shared genes')
    ref = ref[:, genes].copy(); spatial = spatial[:, genes].copy()
    sc.pp.normalize_total(ref, target_sum=1e4); sc.pp.log1p(ref)
    sc.pp.normalize_total(spatial, target_sum=1e4); sc.pp.log1p(spatial)
    tg.pp_adatas(ref, spatial, genes=genes)
    mapping = tg.map_cells_to_space(
        ref, spatial, mode='clusters', cluster_label='_tangram_group',
        density_prior=a.density_prior, device=f'cuda:{a.gpu}',
        num_epochs=1000, learning_rate=0.1, random_state=20260922,
        verbose=True, scale=True, lambda_d=a.lambda_d,
        lambda_g1=a.lambda_g1, lambda_g2=a.lambda_g2, lambda_r=a.lambda_r,
        lambda_count=1.0, lambda_f_reg=1.0,
    )
    groups = mapping.obs['_tangram_group'].astype(str).tolist()
    raw = pd.DataFrame(np.asarray(mapping.X).T, index=spatial.obs_names, columns=groups)
    scores = raw.div(raw.sum(axis=1).replace(0, np.nan), axis=0).fillna(0)
    top = scores.idxmax(axis=1)
    top_score = scores.max(axis=1)
    second = np.partition(scores.to_numpy(), -2, axis=1)[:, -2]
    scores.to_csv(out / 'scores_normalized.csv')
    pd.DataFrame({'spot': scores.index, 'label': top.to_numpy(),
                  'top_score': top_score.to_numpy(),
                  'margin': top_score.to_numpy() - second}).to_csv(out / 'top1_labels.csv', index=False)
    ref_frac = ref.obs['_tangram_group'].astype(str).value_counts(normalize=True).reindex(classes, fill_value=0)
    soft_frac = scores.mean(axis=0).reindex(classes, fill_value=0)
    top_frac = top.value_counts(normalize=True).reindex(classes, fill_value=0)
    top_count = top.value_counts().reindex(classes, fill_value=0)
    pd.DataFrame({'reference_fraction': ref_frac, 'soft_fraction': soft_frac,
                  'top1_fraction': top_frac, 'top1_spots': top_count}).to_csv(out / 'composition.csv')
    effective_d = 1 if a.density_prior and a.lambda_d == 0 else a.lambda_d
    params.update({'state': 'complete', 'reference': 'L1_annotation_0901.h5ad' if a.task == 'stage2_neuron_LGE_MGE_CGE' else 'L2_annotation_0901.h5ad',
        'reference_cells': int(ref.n_obs), 'reference_cells_by_class': ref.obs['_tangram_group'].astype(str).value_counts().to_dict(),
        'spots': int(spatial.n_obs), 'training_genes': len(genes), 'lambda_d_effective': effective_d})
    status_path.write_text(json.dumps(params, indent=2))
except Exception as exc:
    params.update({'state': 'failed', 'error': str(exc), 'traceback': traceback.format_exc()})
    status_path.write_text(json.dumps(params, indent=2))
    raise
