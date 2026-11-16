#!/usr/bin/env python3
"""Plot the four final GW17 cell types separately and together."""
from pathlib import Path
import anndata as ad
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
import numpy as np
import pandas as pd

BASE = Path('/home/cyf/LGE_review/ST')
EXP = BASE / 'tangram_gw17_l0p5_composition_tuning_20261105'
LABELS = EXP / 'final_selected/GW17_selected_hierarchical_labels.csv'
SPATIAL = BASE / 'h5ad/GW17_visiumhd_bin8.h5ad'
OUT = EXP / 'final_selected'
COLORS = {'RGC': '#C62828', 'IPC': '#009688', 'MSN': '#9575CD', 'IN': '#4FC3F7'}
types = ['RGC', 'IPC', 'MSN', 'IN']

sp = ad.read_h5ad(SPATIAL, backed='r')
xy = np.asarray(sp.obsm['spatial'])[:, :2]
spots = sp.obs_names.astype(str)
labels = pd.read_csv(LABELS, dtype={'spot': str}).set_index('spot').reindex(spots)
if labels['final_label'].isna().any():
    raise ValueError('Final hierarchical labels do not cover all GW17 bins')
vals = labels['final_label'].astype(str).to_numpy()
rng = np.random.default_rng(20261105)
order = rng.permutation(len(vals))

fig, axes = plt.subplots(1, 5, figsize=(22, 5.7), dpi=180, constrained_layout=True)
for ax, cell_type in zip(axes[:4], types):
    mask = vals[order] == cell_type
    coords = xy[order][mask]
    ax.scatter(coords[:, 0], coords[:, 1], s=2.5, color=COLORS[cell_type],
               linewidths=0, rasterized=True)
    ax.set_title(f'{cell_type} (n={mask.sum():,})', fontsize=11)
    ax.set_aspect('equal'); ax.invert_yaxis(); ax.set_xticks([]); ax.set_yticks([])
    for spine in ax.spines.values(): spine.set_visible(False)

ax = axes[4]
mask = np.isin(vals[order], types)
coords = xy[order][mask]
colors = [COLORS[t] for t in vals[order][mask]]
ax.scatter(coords[:, 0], coords[:, 1], c=colors, s=2.5, linewidths=0, rasterized=True)
ax.set_title('RGC / IPC / MSN / IN', fontsize=11)
ax.set_aspect('equal'); ax.invert_yaxis(); ax.set_xticks([]); ax.set_yticks([])
for spine in ax.spines.values(): spine.set_visible(False)
handles = [Line2D([0], [0], marker='o', color='w', markerfacecolor=COLORS[t], markersize=7,
                  label=f'{t} (n={(vals == t).sum():,})') for t in types]
ax.legend(handles=handles, frameon=False, loc='lower right', fontsize=8)
fig.suptitle('GW17 final hierarchical Top1 — four cell types (4+1)', fontsize=15)
fig.savefig(OUT / 'GW17_final_4plus1.png', dpi=240, bbox_inches='tight')
fig.savefig(OUT / 'GW17_final_4plus1.pdf', bbox_inches='tight')
plt.close(fig)
print(OUT)
