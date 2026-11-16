#!/usr/bin/env python3
"""Assemble the full GW17 hierarchy using the user-selected RGC/IPC lambda_g1=0.25 run."""
from pathlib import Path
import json
import anndata as ad
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
import numpy as np
import pandas as pd

BASE=Path('/home/cyf/LGE_review/ST')
EXP=BASE/'tangram_gw17_l0p5_composition_tuning_20261105'
OUT=EXP/'final_gw17_rgc_g1_0p25'
OUT.mkdir(parents=True,exist_ok=True)
SOURCES={
 'parent':EXP/'results/lambda_g1_0p25/top1_labels.csv',
 'progenitor_child':EXP/'results/rgc_spread_sweep/lambda_g1_0p25/top1_labels.csv',
 'neuron_child':EXP/'results/fine_sweep/LGE_MGE_CGE_lambda_r_0p025/top1_labels.csv',
 'lge_child':EXP/'results/final_refinement/MSN_IN_lambda_r_0p04/top1_labels.csv',
 'parent_comp':EXP/'results/lambda_g1_0p25/composition.csv',
 'progenitor_comp':EXP/'results/rgc_spread_sweep/lambda_g1_0p25/composition.csv',
 'neuron_comp':EXP/'results/fine_sweep/LGE_MGE_CGE_lambda_r_0p025/composition.csv',
 'lge_comp':EXP/'results/final_refinement/MSN_IN_lambda_r_0p04/composition.csv',
}
for k,p in SOURCES.items():
 if not p.exists(): raise FileNotFoundError(f'{k}: {p}')

def read_labels(path):
 return pd.read_csv(path,dtype={'spot':str}).set_index('spot')['label'].astype(str)
def read_comp(path):
 return pd.read_csv(path,index_col=0)

parent=read_labels(SOURCES['parent'])
prog=read_labels(SOURCES['progenitor_child'])
neuron=read_labels(SOURCES['neuron_child'])
lge=read_labels(SOURCES['lge_child'])
if len(parent)!=57387 or parent.index.has_duplicates: raise ValueError('Unexpected L0.5 labels')
if set(prog.index)!=set(parent.index[parent=='Progenitor']): raise ValueError('RGC/IPC gate does not match selected L0.5 Progenitor')
if set(neuron.index)!=set(parent.index[parent=='Neuron']): raise ValueError('LGE/MGE/CGE gate does not match selected L0.5 Neuron')
if set(lge.index)!=set(neuron.index[neuron=='LGE']): raise ValueError('MSN/IN gate does not match selected LGE')

stage2=parent.copy(); stage2.loc[prog.index]=prog; stage2.loc[neuron.index]=neuron
final=stage2.copy(); final.loc[lge.index]=lge
labels=pd.DataFrame({'spot':parent.index,'stage1_parent':parent.values,
                     'stage2_label':stage2.reindex(parent.index).values,
                     'final_label':final.reindex(parent.index).values})
labels.to_csv(OUT/'GW17_full_hierarchical_labels.csv',index=False)

levels=[('L0.5',read_comp(SOURCES['parent_comp']),parent),
        ('Progenitor→RGC/IPC',read_comp(SOURCES['progenitor_comp']),prog),
        ('Neuron→LGE/MGE/CGE',read_comp(SOURCES['neuron_comp']),neuron),
        ('LGE→MSN/IN',read_comp(SOURCES['lge_comp']),lge)]
rows=[]
for level,comp,lab in levels:
 for typ,row in comp.iterrows():
  n=int((lab==typ).sum())
  rows.append({'level':level,'cell_type':typ,'reference_fraction':float(row.reference_fraction),
               'soft_fraction':float(row.soft_fraction),'top1_fraction':float(row.top1_fraction),
               'top1_spots':n,'difference_pp':100*(float(row.top1_fraction)-float(row.reference_fraction))})
pd.DataFrame(rows).to_csv(OUT/'GW17_branch_proportions.csv',index=False)

rp=read_comp(SOURCES['parent_comp']).reference_fraction
rg=read_comp(SOURCES['progenitor_comp']).reference_fraction
rn=read_comp(SOURCES['neuron_comp']).reference_fraction
rl=read_comp(SOURCES['lge_comp']).reference_fraction
ref_final={'RGC':rp.Progenitor*rg.RGC,'IPC':rp.Progenitor*rg.IPC,
           'MSN':rp.Neuron*rn.LGE*rl.MSN,'IN':rp.Neuron*rn.LGE*rl.IN,
           'MGE':rp.Neuron*rn.MGE,'CGE':rp.Neuron*rn.CGE,'Others':rp.Others}
counts=final.value_counts()
rows=[]
for typ,ref in ref_final.items():
 n=int(counts.get(typ,0)); frac=n/len(final)
 rows.append({'cell_type':typ,'reference_fraction':float(ref),'top1_fraction':frac,
              'top1_spots':n,'difference_pp':100*(frac-float(ref))})
pd.DataFrame(rows).to_csv(OUT/'GW17_final_overall_proportions.csv',index=False)

sp=ad.read_h5ad(BASE/'h5ad/GW17_visiumhd_bin8.h5ad',backed='r')
xy=np.asarray(sp.obsm['spatial'])[:,:2]; order_ids=sp.obs_names.astype(str)
f=final.reindex(order_ids).to_numpy()
if pd.isna(f).any(): raise ValueError('Final labels do not cover all spatial bins')
palette={'RGC':'#C62828','IPC':'#009688','MSN':'#9575CD','IN':'#4FC3F7',
         'MGE':'#F4A259','CGE':'#8D6E63','Others':'#999999'}
types=['RGC','IPC','MSN','IN']
rng=np.random.default_rng(20261105); order=rng.permutation(len(f))
fig,axes=plt.subplots(1,5,figsize=(22,5.7),dpi=180,constrained_layout=True)
for ax,t in zip(axes[:4],types):
 m=f[order]==t; ax.scatter(xy[order[m],0],xy[order[m],1],s=2.5,c=palette[t],linewidths=0,rasterized=True)
 ax.set_title(f'{t} (n={m.sum():,})',fontsize=11); ax.set_aspect('equal');ax.invert_yaxis();ax.set_xticks([]);ax.set_yticks([])
 for s in ax.spines.values():s.set_visible(False)
ax=axes[4];m=np.isin(f[order],types)
ax.scatter(xy[order[m],0],xy[order[m],1],c=[palette[t] for t in f[order][m]],s=2.5,linewidths=0,rasterized=True)
ax.set_title('RGC / IPC / MSN / IN',fontsize=11);ax.set_aspect('equal');ax.invert_yaxis();ax.set_xticks([]);ax.set_yticks([])
for s in ax.spines.values():s.set_visible(False)
handles=[Line2D([0],[0],marker='o',color='w',markerfacecolor=palette[t],markersize=7,label=f'{t} (n={int(counts.get(t,0)):,})') for t in types]
axes[4].legend(handles=handles,frameon=False,loc='lower right',fontsize=8)
fig.suptitle('GW17 final hierarchical Top1 — selected RGC/IPC lambda_g1=0.25 (4+1)',fontsize=14)
fig.savefig(OUT/'GW17_final_4plus1_lambda_g1_0p25.png',dpi=240,bbox_inches='tight')
fig.savefig(OUT/'GW17_final_4plus1_lambda_g1_0p25.pdf',bbox_inches='tight')
plt.close(fig)

fig,ax=plt.subplots(figsize=(9,7),dpi=180,constrained_layout=True)
rng=np.random.default_rng(20261105); order=rng.permutation(len(f))
for t in ['Others','CGE','MGE','IN','MSN','IPC','RGC']:
 m=f[order]==t;ax.scatter(xy[order[m],0],xy[order[m],1],s=1.7,c=palette[t],linewidths=0,rasterized=True)
ax.set_aspect('equal');ax.invert_yaxis();ax.set_xticks([]);ax.set_yticks([])
for s in ax.spines.values():s.set_visible(False)
handles=[Line2D([0],[0],marker='o',color='w',markerfacecolor=palette[t],markersize=7,label=f'{t} (n={int(counts.get(t,0)):,})') for t in ['RGC','IPC','MSN','IN','MGE','CGE','Others']]
ax.legend(handles=handles,frameon=False,loc='lower center',bbox_to_anchor=(.5,-.05),ncol=4,fontsize=8)
ax.set_title('GW17 full final hierarchical Top1 map — all 7 labels')
fig.savefig(OUT/'GW17_full_hierarchy_lambda_g1_0p25.png',dpi=240,bbox_inches='tight')
fig.savefig(OUT/'GW17_full_hierarchy_lambda_g1_0p25.pdf',bbox_inches='tight')
plt.close(fig)

manifest={
 'sample':'GW17','reference_age':'GW18','labels':'Top1 inherited branch gates','posthoc_correction':False,
 'stage1_parent':{'lambda_g1':0.25,'lambda_g2':0,'lambda_r':0.01,'density_prior':'uniform','genes':447},
 'stage2_progenitor_RGC_IPC':{'lambda_g1':0.25,'lambda_g2':0,'lambda_r':0.034,'density_prior':'rna_count_based','lambda_d_effective':1,'genes':300},
 'stage2_neuron_LGE_MGE_CGE':{'lambda_g1':1,'lambda_g2':0,'lambda_r':0.025,'density_prior':'rna_count_based','lambda_d_effective':1,'genes':440},
 'stage3_LGE_MSN_IN':{'lambda_g1':1,'lambda_g2':0,'lambda_r':0.04,'density_prior':'rna_count_based','lambda_d_effective':1,'genes':300},
 'seed':20260922,'epochs':1000,'final_spots':int(len(final)),
 'final_counts':{str(k):int(v) for k,v in counts.items()}}
(OUT/'selected_parameters.json').write_text(json.dumps(manifest,indent=2))
print(OUT)
