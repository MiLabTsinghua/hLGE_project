#!/usr/bin/env python3
"""Plot the GW25 L0.5->L2 cascade and final four focal types."""
from pathlib import Path
import anndata as ad
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
import numpy as np
import pandas as pd

BASE=Path('/home/cyf/LGE_review/ST')
EXP=BASE/'tangram_gw25_lambda_r002_downstream_20261104'
LABELS=EXP/'results/GW25/hierarchical_final/hierarchical_labels.csv'
OUT=EXP/'figures'; OUT.mkdir(parents=True,exist_ok=True)
COLORS={
 'Progenitor':'#009688','Neuron':'#9575CD','Others':'#BDBDBD',
 'RGC':'#C62828','IPC':'#009688','LGE':'#9575CD','MGE':'#F9A825','CGE':'#607D8B',
 'MSN':'#9575CD','IN':'#4FC3F7'
}
raw=ad.read_h5ad(BASE/'h5ad/GW25_visiumhd_bin8.h5ad',backed='r')
spots=pd.Index(raw.obs_names.astype(str)); xy=np.asarray(raw.obsm['spatial'],dtype=float)[:,:2]; raw.file.close()
t=pd.read_csv(LABELS,dtype={'spot':str}).set_index('spot').reindex(spots)
if t.isna().any().any(): raise ValueError('Cascade labels do not cover every spatial spot')
rng=np.random.default_rng(20261104)

levels=[('L0.5 parent','stage1_parent',['Progenitor','Neuron','Others']),
        ('Stage 2','stage2_combined',['RGC','IPC','LGE','MGE','CGE','Others']),
        ('Final hierarchy','final_label',['RGC','IPC','MSN','IN','MGE','CGE','Others'])]
fig,axs=plt.subplots(1,3,figsize=(18,6.2),dpi=200)
for ax,(title,col,classes) in zip(axs,levels):
 lab=t[col].astype(str).to_numpy(); ix=rng.permutation(len(lab))
 ax.scatter(xy[ix,0],xy[ix,1],c=[COLORS[x] for x in lab[ix]],s=.7,linewidths=0,rasterized=True)
 counts=' | '.join(f'{ct} {int((lab==ct).sum()):,}' for ct in classes if (lab==ct).any())
 ax.set_title(f'GW25 — {title}\n{counts}',fontsize=8.5)
 ax.set_aspect('equal'); ax.invert_yaxis(); ax.set_axis_off()
handles=[Line2D([0],[0],marker='o',color='w',markerfacecolor=COLORS[x],markersize=7,label=x)
         for x in ['RGC','IPC','MSN','IN','MGE','CGE','Others']]
fig.legend(handles=handles,loc='lower center',ncol=7,frameon=False)
fig.suptitle('GW25 Tangram cascade from L0.5 lambda_r=0.02',fontsize=14)
fig.tight_layout(rect=(0,.07,1,.92),w_pad=.7)
fig.savefig(OUT/'GW25_lambda_r002_all_levels.png',dpi=220,bbox_inches='tight')
fig.savefig(OUT/'GW25_lambda_r002_all_levels.pdf',bbox_inches='tight'); plt.close(fig)

focal=['RGC','IPC','MSN','IN']; lab=t['final_label'].astype(str).to_numpy()
fig,axs=plt.subplots(1,5,figsize=(24,5.5),dpi=190)
for ax,ct in zip(axs[:4],focal):
 mask=lab==ct
 ax.scatter(xy[mask,0],xy[mask,1],s=2.0,c=COLORS[ct],linewidths=0,rasterized=True)
 ax.set_title(f'{ct} (n={int(mask.sum()):,})',fontsize=11)
 ax.set_aspect('equal'); ax.invert_yaxis(); ax.set_axis_off()
ax=axs[4]; ix=rng.permutation(len(lab)); keep=np.isin(lab[ix],focal)
ax.scatter(xy[ix][keep,0],xy[ix][keep,1],c=[COLORS[x] for x in lab[ix][keep]],s=2.0,linewidths=0,rasterized=True)
counts=' | '.join(f'{ct} {int((lab==ct).sum()):,}' for ct in focal)
ax.set_title(f'Four types merged\n{counts}',fontsize=10)
ax.set_aspect('equal'); ax.invert_yaxis(); ax.set_axis_off()
fig.suptitle('GW25 final RGC / IPC / MSN / IN Top1 maps',fontsize=14)
fig.tight_layout(rect=(0,0,1,.92),w_pad=.4)
fig.savefig(OUT/'GW25_lambda_r002_4plus1.png',dpi=220,bbox_inches='tight')
fig.savefig(OUT/'GW25_lambda_r002_4plus1.pdf',bbox_inches='tight'); plt.close(fig)
print(OUT/'GW25_lambda_r002_all_levels.png')
print(OUT/'GW25_lambda_r002_4plus1.png')