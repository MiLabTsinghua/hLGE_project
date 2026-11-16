#!/usr/bin/env python3
"""Assemble GW13 hierarchical Top1 labels, compositions, and review maps."""
import json
from pathlib import Path
import anndata as ad
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

BASE=Path('/home/cyf/LGE_review/ST')
ROOT=BASE/'tangram_gw13_gw17param_analog_20261105'
OUT=ROOT/'results/GW13/final'
OUT.mkdir(parents=True,exist_ok=True)
R=ROOT/'results/GW13'
def load_labels(task):
    d=pd.read_csv(R/task/'top1_labels.csv',dtype={'spot':str})
    return dict(zip(d.spot,d.label))

stage1=load_labels('stage1_parent')
prog=load_labels('stage2_progenitor_RGC_IPC')
neur=load_labels('stage2_neuron_LGE_MGE_CGE')
lge=load_labels('stage3_LGE_MSN_IN')
sp=ad.read_h5ad(BASE/'h5ad/GW13_visiumhd_bin8.h5ad',backed='r')
spots=sp.obs_names.astype(str)
final=[]
for sid in spots:
    parent=stage1.get(sid,'Unmapped')
    if parent=='Progenitor': label=prog.get(sid,'Progenitor_unresolved')
    elif parent=='Neuron':
        child=neur.get(sid,'Neuron_unresolved')
        label=lge.get(sid,'LGE_unresolved') if child=='LGE' else child
    else: label=parent
    final.append(label)
xy=np.asarray(sp.obsm['spatial'])
df=pd.DataFrame({'spot':spots,'x':xy[:,0],'y':xy[:,1], 'stage1': [stage1.get(s,'Unmapped') for s in spots], 'final_label':final})
df.to_csv(OUT/'GW13_hierarchical_top1_labels.csv',index=False)

class_order=['Progenitor','Neuron','Others']
rows=[]
for name, mapping, classes in [
    ('stage1_parent',stage1,['Progenitor','Neuron','Others']),
    ('stage2_progenitor_RGC_IPC',prog,['RGC','IPC']),
    ('stage2_neuron_LGE_MGE_CGE',neur,['LGE','MGE','CGE']),
    ('stage3_LGE_MSN_IN',lge,['MSN','IN']),
]:
    comp=pd.read_csv(R/name/'composition.csv',index_col=0)
    for lab,row in comp.iterrows():
        rows.append({'stage':name,'label':lab,**row.to_dict()})
pd.DataFrame(rows).to_csv(OUT/'GW13_stage_compositions.csv',index=False)
pd.DataFrame({'spots':pd.Series(final).value_counts().reindex(['RGC','IPC','MSN','IN','MGE','CGE','Others','Progenitor_unresolved','Neuron_unresolved','LGE_unresolved'],fill_value=0)}).to_csv(OUT/'GW13_final_top1_counts.csv')

colors={'RGC':'#C62828','IPC':'#009688','MSN':'#9575CD','IN':'#4FC3F7','LGE':'#66A61E','MGE':'#E6AB02','CGE':'#A6761D','Others':'#AFAFAF'}
four=['RGC','IPC','MSN','IN']
fig,axs=plt.subplots(1,5,figsize=(21,5.2),constrained_layout=True)
fig.suptitle('GW13 hLGE — Tangram Top1 (GW17 finalized parameter analog)',fontsize=17,fontweight='bold')
for ax,lab in zip(axs[:4],four):
    ax.scatter(xy[:,0],xy[:,1],s=1.0,c='#e5e5e5',linewidths=0,rasterized=True)
    m=np.asarray(final)==lab
    ax.scatter(xy[m,0],xy[m,1],s=1.35,c=colors[lab],linewidths=0,rasterized=True)
    ax.set_title(f'{lab}  n={int(m.sum()):,}',fontsize=12)
    ax.set_aspect('equal'); ax.invert_yaxis(); ax.axis('off')
ax=axs[4]
ax.scatter(xy[:,0],xy[:,1],s=1.0,c='#e5e5e5',linewidths=0,rasterized=True)
for lab in ['IN','MSN','IPC','RGC']:
    m=np.asarray(final)==lab
    ax.scatter(xy[m,0],xy[m,1],s=1.35,c=colors[lab],linewidths=0,label=f'{lab} (n={int(m.sum()):,})',rasterized=True)
ax.set_title('RGC / IPC / MSN / IN',fontsize=12)
ax.legend(loc='lower left',frameon=False,fontsize=8,markerscale=4)
ax.set_aspect('equal'); ax.invert_yaxis(); ax.axis('off')
fig.savefig(OUT/'GW13_4plus1_spatial.png',dpi=300,bbox_inches='tight'); fig.savefig(OUT/'GW13_4plus1_spatial.pdf',bbox_inches='tight'); plt.close(fig)

fig,ax=plt.subplots(figsize=(7.4,6.6),constrained_layout=True)
ax.scatter(xy[:,0],xy[:,1],s=1.0,c='#ededed',linewidths=0,rasterized=True)
for lab in ['CGE','MGE','IN','MSN','IPC','RGC','Others']:
    m=np.asarray(final)==lab
    if m.any(): ax.scatter(xy[m,0],xy[m,1],s=1.25,c=colors.get(lab,'#888888'),linewidths=0,label=f'{lab} (n={int(m.sum()):,})',rasterized=True)
ax.set_title('GW13 hLGE — final hierarchical Top1 labels',fontsize=14,fontweight='bold')
ax.legend(loc='best',frameon=False,fontsize=9,markerscale=4)
ax.set_aspect('equal'); ax.invert_yaxis(); ax.axis('off')
fig.savefig(OUT/'GW13_full_hierarchy_spatial.png',dpi=300,bbox_inches='tight'); fig.savefig(OUT/'GW13_full_hierarchy_spatial.pdf',bbox_inches='tight'); plt.close(fig)

params=json.load(open(ROOT/'results/GW13/stage1_parent/status.json'))
params['downstream']={k:json.load(open(R/k/'status.json')) for k in ['stage2_progenitor_RGC_IPC','stage2_neuron_LGE_MGE_CGE','stage3_LGE_MSN_IN']}
json.dump(params,open(OUT/'GW13_parameters_and_status.json','w'),indent=2)
print(OUT)
print(pd.Series(final).value_counts().reindex(['Progenitor','RGC','IPC','Neuron','MSN','IN','LGE','MGE','CGE','Others'],fill_value=0).to_string())
