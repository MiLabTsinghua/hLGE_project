#!/usr/bin/env python3
"""Create a consistent review package for the currently selected Tangram results."""
from pathlib import Path
import json
import anndata as ad
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

ST=Path('/home/cyf/LGE_review/ST')
OUT=ST/'tangram_current_GW13_GW17_GW25_20261105'
for d in ['GW13','GW17','GW25','overview','tables']:
    (OUT/d).mkdir(parents=True,exist_ok=True)

sources={
 'GW13': {
  'h5ad':ST/'h5ad/GW13_visiumhd_bin8.h5ad',
  'labels':ST/'tangram_gw13_gw17param_analog_20261105/results/GW13/candidate_g1_0p1_RGCIPC_g1_2p25_MSNIN_review/candidate_labels.csv',
  'label_col':'label','label_id_col':'spot','age':'GW13',
 },
 'GW17': {
  'h5ad':ST/'h5ad/GW17_visiumhd_bin8.h5ad',
  'labels':ST/'tangram_gw17_l0p5_composition_tuning_20261105/final_gw17_rgc_g1_0p25/GW17_full_hierarchical_labels.csv',
  'label_col':'final_label','label_id_col':'spot','age':'GW18',
 },
 'GW25': {
  'h5ad':ST/'h5ad/GW25_visiumhd_bin8.h5ad',
  'labels':ST/'tangram_gw25_lambda_r002_downstream_20261104/results/GW25/hierarchical_final/hierarchical_labels.csv',
  'label_col':'final_label','label_id_col':'spot','age':'GW26',
 },
}
colors={'RGC':'#C62828','IPC':'#009688','MSN':'#9575CD','IN':'#4FC3F7',
        'MGE':'#E6AB02','CGE':'#A6761D','Others':'#AFAFAF'}
four=['RGC','IPC','MSN','IN']
all_labels=['RGC','IPC','MSN','IN','MGE','CGE','Others']
sample_data={}
overall=[]
for sample,cfg in sources.items():
    sp=ad.read_h5ad(cfg['h5ad'],backed='r')
    ids=sp.obs_names.astype(str)
    xy=np.asarray(sp.obsm['spatial'])
    raw=pd.read_csv(cfg['labels'],dtype={cfg['label_id_col']:str})
    lab=dict(zip(raw[cfg['label_id_col']].astype(str),raw[cfg['label_col']].astype(str)))
    labs=np.array([lab.get(s,'Unmapped') for s in ids],dtype=object)
    coords=pd.DataFrame({'spot':ids,'x':xy[:,0],'y':xy[:,1],'final_label':labs})
    coords.to_csv(OUT/sample/f'{sample}_current_final_labels.csv',index=False)
    sample_data[sample]=(xy,labs)
    counts=pd.Series(labs).value_counts()
    for typ in all_labels:
        n=int(counts.get(typ,0))
        overall.append({'sample':sample,'reference_age':cfg['age'],'cell_type':typ,'spots':n,'fraction':n/len(ids),'percent':100*n/len(ids),'total_spots':len(ids)})

    fig,axs=plt.subplots(1,5,figsize=(21,5.1),constrained_layout=True)
    fig.suptitle(f'{sample} hLGE — current hierarchical Tangram Top1',fontsize=16,fontweight='bold')
    for ax,typ in zip(axs[:4],four):
        ax.scatter(xy[:,0],xy[:,1],s=0.95,c='#e5e5e5',linewidths=0,rasterized=True)
        mask=labs==typ
        ax.scatter(xy[mask,0],xy[mask,1],s=1.25,c=colors[typ],linewidths=0,rasterized=True)
        ax.set_title(f'{typ}  n={int(mask.sum()):,}',fontsize=11)
        ax.set_aspect('equal'); ax.invert_yaxis(); ax.axis('off')
    ax=axs[4]
    ax.scatter(xy[:,0],xy[:,1],s=0.95,c='#e5e5e5',linewidths=0,rasterized=True)
    for typ in ['IN','MSN','IPC','RGC']:
        mask=labs==typ
        ax.scatter(xy[mask,0],xy[mask,1],s=1.25,c=colors[typ],linewidths=0,label=f'{typ} (n={int(mask.sum()):,})',rasterized=True)
    ax.set_title('RGC / IPC / MSN / IN',fontsize=11)
    ax.legend(loc='lower left',frameon=False,fontsize=8,markerscale=3)
    ax.set_aspect('equal'); ax.invert_yaxis(); ax.axis('off')
    fig.savefig(OUT/sample/f'{sample}_current_4plus1.png',dpi=280,bbox_inches='tight')
    fig.savefig(OUT/sample/f'{sample}_current_4plus1.pdf',bbox_inches='tight'); plt.close(fig)

    fig,ax=plt.subplots(figsize=(7.8,6.6),constrained_layout=True)
    ax.scatter(xy[:,0],xy[:,1],s=.95,c='#ededed',linewidths=0,rasterized=True)
    for typ in ['CGE','MGE','IN','MSN','IPC','RGC','Others']:
        mask=labs==typ
        if mask.any(): ax.scatter(xy[mask,0],xy[mask,1],s=1.3,c=colors[typ],linewidths=0,label=f'{typ} (n={int(mask.sum()):,})',rasterized=True)
    ax.set_title(f'{sample} hLGE — final hierarchical Top1',fontsize=14,fontweight='bold')
    ax.legend(loc='best',frameon=False,fontsize=9,markerscale=3)
    ax.set_aspect('equal'); ax.invert_yaxis(); ax.axis('off')
    fig.savefig(OUT/sample/f'{sample}_current_full_hierarchy.png',dpi=280,bbox_inches='tight')
    fig.savefig(OUT/sample/f'{sample}_current_full_hierarchy.pdf',bbox_inches='tight'); plt.close(fig)

pd.DataFrame(overall).to_csv(OUT/'tables/current_final_type_counts.csv',index=False)

# Unified branch-level reference/soft/Top1 proportions.
branch_rows=[]
def read_comp(sample,level,path,spot_n=None):
    d=pd.read_csv(path,index_col=0)
    for typ,row in d.iterrows():
        n=row.get('top1_spots',np.nan)
        if pd.isna(n) and spot_n is not None: n=round(float(row['top1_fraction'])*spot_n)
        branch_rows.append({'sample':sample,'level':level,'cell_type':typ,
            'reference_fraction':row.get('reference_fraction',np.nan),
            'soft_fraction':row.get('soft_fraction',np.nan),
            'top1_fraction':row.get('top1_fraction',np.nan),'top1_spots':int(n) if pd.notna(n) else np.nan})

g13=ST/'tangram_gw13_gw17param_analog_20261105/results/GW13'
read_comp('GW13','L0.5 all spots',g13/'stage1_parent/composition.csv')
read_comp('GW13','Progenitor → RGC/IPC',g13/'sweeps/stage2_progenitor_RGC_IPC/lambda_g1_0p1/composition.csv')
read_comp('GW13','Neuron → LGE/MGE/CGE',g13/'stage2_neuron_LGE_MGE_CGE/composition.csv')
read_comp('GW13','LGE → MSN/IN',g13/'sweeps/stage3_LGE_MSN_IN/lambda_g1_2p25/composition.csv')

g17=ST/'tangram_gw17_l0p5_composition_tuning_20261105'
read_comp('GW17','L0.5 all spots',g17/'results/lambda_g1_0p25/composition.csv')
d=pd.read_csv(g17/'final_gw17_rgc_g1_0p25/GW17_branch_proportions.csv')
for _,r in d.iterrows():
    if str(r['level']).lower() in ['l0.5','l0.5 all spots']:
        continue
    branch_rows.append({'sample':'GW17','level':r['level'],'cell_type':r['cell_type'],'reference_fraction':r['reference_fraction'],'soft_fraction':r['soft_fraction'],'top1_fraction':r['top1_fraction'],'top1_spots':int(r['top1_spots'])})

g25=ST/'tangram_gw25_lambda_r002_downstream_20261104'
read_comp('GW25','L0.5 all spots',ST/'tangram_gw25_stage1_bold_sweep_20261104/results/lambda_r_0.02/GW25/composition.csv',78548)
d=pd.read_csv(g25/'results/GW25/hierarchical_final/branch_compositions.csv')
g25counts={'stage2_progenitor_RGC_IPC':6863,'stage2_neuron_LGE_MGE_CGE':66155,'stage3_LGE_MSN_IN':24708}
names={'stage2_progenitor_RGC_IPC':'Progenitor → RGC/IPC','stage2_neuron_LGE_MGE_CGE':'Neuron → LGE/MGE/CGE','stage3_LGE_MSN_IN':'LGE → MSN/IN'}
labels={'stage2_progenitor_RGC_IPC':['RGC','IPC'],'stage2_neuron_LGE_MGE_CGE':['LGE','MGE','CGE'],'stage3_LGE_MSN_IN':['MSN','IN']}
for _,r in d.iterrows():
    task=r['task']; n=round(float(r['top1_fraction'])*g25counts[task])
    branch_rows.append({'sample':'GW25','level':names[task],'cell_type':r['cell_type'],'reference_fraction':r['reference_fraction'],'soft_fraction':r['soft_fraction'],'top1_fraction':r['top1_fraction'],'top1_spots':n})
pd.DataFrame(branch_rows).to_csv(OUT/'tables/current_branch_proportions.csv',index=False)

# Shared 3 × 5 review panel.
fig,axs=plt.subplots(3,5,figsize=(21,14.5),constrained_layout=True)
for ri,sample in enumerate(['GW13','GW17','GW25']):
    xy,labs=sample_data[sample]
    for ci,typ in enumerate(four):
        ax=axs[ri,ci]
        ax.scatter(xy[:,0],xy[:,1],s=.7,c='#e5e5e5',linewidths=0,rasterized=True)
        mask=labs==typ
        ax.scatter(xy[mask,0],xy[mask,1],s=.9,c=colors[typ],linewidths=0,rasterized=True)
        ax.set_title(f'{sample} — {typ} n={int(mask.sum()):,}' if ci==0 else f'{typ} n={int(mask.sum()):,}',fontsize=10)
        ax.set_aspect('equal'); ax.invert_yaxis(); ax.axis('off')
    ax=axs[ri,4]
    ax.scatter(xy[:,0],xy[:,1],s=.7,c='#e5e5e5',linewidths=0,rasterized=True)
    for typ in ['IN','MSN','IPC','RGC']:
        mask=labs==typ
        ax.scatter(xy[mask,0],xy[mask,1],s=.9,c=colors[typ],linewidths=0,label=typ,rasterized=True)
    ax.set_title('Four-class merged',fontsize=10); ax.legend(loc='lower left',frameon=False,fontsize=7,markerscale=3)
    ax.set_aspect('equal'); ax.invert_yaxis(); ax.axis('off')
fig.suptitle('Current Tangram hierarchical Top1 results — GW13 / GW17 / GW25',fontsize=17,fontweight='bold')
fig.savefig(OUT/'overview/GW13_GW17_GW25_current_4plus1.png',dpi=260,bbox_inches='tight')
fig.savefig(OUT/'overview/GW13_GW17_GW25_current_4plus1.pdf',bbox_inches='tight'); plt.close(fig)

print(OUT)
