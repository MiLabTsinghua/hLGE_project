#!/usr/bin/env python3
"""Run one age-matched GW13 Tangram cluster mapping sensitivity."""
import argparse
import json
import traceback
from pathlib import Path
import anndata as ad
import numpy as np
import pandas as pd
import scanpy as sc
import tangram as tg

BASE = Path("/home/cyf/LGE_review/ST")
L1 = "L1_annotation_0901"
L2 = "L2_annotation_0901"
p = argparse.ArgumentParser()
p.add_argument("--sample", required=True, choices=["GW13", "GW17", "GW25"])
p.add_argument("--age", required=True, choices=["GW13", "GW18", "GW26"])
p.add_argument("--task", required=True, choices=["stage1_parent", "stage2_progenitor_RGC_IPC", "stage2_neuron_LGE_MGE_CGE", "stage3_LGE_MSN_IN"])
p.add_argument("--spatial", required=True)
p.add_argument("--genes", required=True)
p.add_argument("--outdir", required=True)
p.add_argument("--gpu", type=int, default=0)
p.add_argument("--lambda-r", type=float, default=0.0)
p.add_argument("--lambda-g1", type=float, default=1.0)
p.add_argument("--lambda-g2", type=float, default=0.0)
p.add_argument("--lambda-d", type=float, default=1.0)
p.add_argument("--scale", choices=["true", "false"], default="true")
p.add_argument("--density-prior", choices=["rna_count_based", "uniform", "none"], default="rna_count_based")
a = p.parse_args()
scale = a.scale == "true"
density_prior = None if a.density_prior == "none" else a.density_prior
out = Path(a.outdir); out.mkdir(parents=True, exist_ok=True)
status_path = out / "status.json"
params = {"lambda_r": a.lambda_r, "lambda_g1": a.lambda_g1, "lambda_g2": a.lambda_g2,
          "scale": scale, "density_prior": a.density_prior}
status_path.write_text(json.dumps({"state": "running", "sample": a.sample, "age": a.age, "task": a.task, **params}, indent=2))
try:
    source = "L1_annotation_0901.h5ad" if a.task in {"stage1_parent", "stage2_neuron_LGE_MGE_CGE"} else "L2_annotation_0901.h5ad"
    ref = ad.read_h5ad(BASE / "h5ad" / source)
    age_ok = ref.obs["gw"].astype(str).to_numpy() == a.age
    l1 = ref.obs[L1].astype(str).to_numpy()
    if a.task == "stage1_parent":
        labels = np.where(l1 == "Progenitor", "Progenitor",
                 np.where(np.isin(l1, ["LGE", "MGE", "CGE"]), "Neuron", "Others"))
        keep = age_ok
        classes = ["Progenitor", "Neuron", "Others"]
    elif a.task == "stage2_progenitor_RGC_IPC":
        l2 = ref.obs[L2].astype(str).to_numpy()
        labels = l2
        keep = age_ok & (l1 == "Progenitor") & np.isin(l2, ["RGC", "IPC"])
        classes = ["RGC", "IPC"]
    elif a.task == "stage2_neuron_LGE_MGE_CGE":
        labels = l1
        keep = age_ok & np.isin(l1, ["LGE", "MGE", "CGE"])
        classes = ["LGE", "MGE", "CGE"]
    else:
        l2 = ref.obs[L2].astype(str).to_numpy()
        labels = l2
        keep = age_ok & (l1 == "LGE") & np.isin(l2, ["MSN", "IN"])
        classes = ["MSN", "IN"]
    ref = ref[keep].copy()
    ref.obs["_tangram_group"] = pd.Categorical(labels[keep], categories=classes)
    spatial = ad.read_h5ad(a.spatial)
    genes = [g for g in Path(a.genes).read_text().splitlines() if g in ref.var_names and g in spatial.var_names]
    if len(genes) < 100:
        raise ValueError(f"Only {len(genes)} shared training genes")
    ref = ref[:, genes].copy(); spatial = spatial[:, genes].copy()
    sc.pp.normalize_total(ref, target_sum=1e4); sc.pp.log1p(ref)
    sc.pp.normalize_total(spatial, target_sum=1e4); sc.pp.log1p(spatial)
    tg.pp_adatas(ref, spatial, genes=genes)
    mapping = tg.map_cells_to_space(
        ref, spatial, mode="clusters", cluster_label="_tangram_group",
        density_prior=density_prior, device=f"cuda:{a.gpu}",
        num_epochs=1000, learning_rate=0.1, random_state=20260922,
        verbose=True, scale=scale, lambda_d=a.lambda_d, lambda_g1=a.lambda_g1, lambda_g2=a.lambda_g2,
        lambda_r=a.lambda_r, lambda_count=1, lambda_f_reg=1,
    )
    mapping.write(out / "mapping.h5ad")
    group_names = mapping.obs["_tangram_group"].astype(str).tolist()
    raw = pd.DataFrame(np.asarray(mapping.X).T, index=spatial.obs_names, columns=group_names)
    scores = raw.div(raw.sum(axis=1).replace(0, np.nan), axis=0).fillna(0)
    top = scores.idxmax(axis=1)
    top_score = scores.max(axis=1)
    second = np.partition(scores.to_numpy(), -2, axis=1)[:, -2]
    margin = top_score.to_numpy() - second
    scores.to_csv(out / "scores_normalized.csv")
    pd.DataFrame({"spot": scores.index, "label": top.to_numpy(), "top_score": top_score.to_numpy(), "margin": margin}).to_csv(out / "top1_labels.csv", index=False)
    spatial.obsm["tangram_scores"] = scores.to_numpy(dtype=np.float32)
    spatial.uns["tangram_groups"] = group_names
    spatial.obs["tangram_top1"] = top.astype(str).to_numpy()
    spatial.obs["tangram_top_score"] = top_score.to_numpy(dtype=np.float32)
    spatial.obs["tangram_margin"] = margin.astype(np.float32)
    spatial.write(out / "spatial_annotated.h5ad")
    ref_frac = ref.obs["_tangram_group"].value_counts(normalize=True).reindex(classes, fill_value=0)
    soft_frac = scores.mean(axis=0).reindex(classes, fill_value=0)
    top_frac = top.value_counts(normalize=True).reindex(classes, fill_value=0)
    pd.DataFrame({"reference_fraction": ref_frac, "soft_fraction": soft_frac, "top1_fraction": top_frac}).to_csv(out / "composition.csv")
    status_path.write_text(json.dumps({
        "state": "complete", "sample": a.sample, "reference_age": a.age, "task": a.task,
        "reference": source, "reference_cells": int(ref.n_obs),
        "reference_cells_by_class": ref.obs["_tangram_group"].astype(str).value_counts().to_dict(),
        "spots": int(spatial.n_obs), "training_genes": len(genes), "gene_list": a.genes,
        "density_prior": a.density_prior, "scale": scale, "lambda_d": a.lambda_d,
        "lambda_g1": a.lambda_g1, "lambda_g2": a.lambda_g2, "lambda_r": a.lambda_r,
        "lambda_count": 1, "lambda_f_reg": 1, "epochs": 1000,
    }, indent=2))
except Exception as exc:
    status_path.write_text(json.dumps({"state": "failed", "error": str(exc), "traceback": traceback.format_exc()}, indent=2))
    raise


