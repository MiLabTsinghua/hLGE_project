#!/usr/bin/env python3
"""Continue the GW25 Top1 Tangram cascade from the L0.5 lambda_r=0.02 run."""
import json
import os
import subprocess
from pathlib import Path

import anndata as ad
import pandas as pd

BASE = Path('/home/cyf/LGE_review/ST')
EXP = BASE / 'tangram_gw25_lambda_r002_downstream_20261104'
STAGE1 = BASE / 'tangram_gw25_stage1_bold_sweep_20261104/results/lambda_r_0.02/GW25'
GENE_ROOT = BASE / 'tangram_hierarchical_age_matched_20261031/genes/GW25'
PYTHON = '/home/cyf/.conda/envs/cellbender/bin/python'
RUNNER = EXP / 'code/run_tangram_task.py'
SPATIAL = BASE / 'h5ad/GW25_visiumhd_bin8.h5ad'
AGE = 'GW26'
TASKS = {
    'stage2_progenitor_RGC_IPC': {'parent':'Progenitor','lambda_r':0.0},
    'stage2_neuron_LGE_MGE_CGE': {'parent':'Neuron','lambda_r':0.01},
    'stage3_LGE_MSN_IN': {'parent':'LGE','lambda_r':0.05},
}


def labels(path):
    return pd.read_csv(path, dtype={'spot':str}).set_index('spot')['label'].astype(str)


def run_batch(jobs):
    for start in range(0, len(jobs), 2):
        running=[]
        for gpu, (task, spatial_path, lam) in enumerate(jobs[start:start+2]):
            out=EXP/'results/GW25'/task
            status=out/'status.json'
            if status.exists() and (out/'top1_labels.csv').exists():
                st=json.loads(status.read_text())
                if st.get('state')=='complete' and float(st.get('lambda_r',-1))==lam:
                    continue
            genes=GENE_ROOT/task/'genes.txt'
            if not genes.is_file(): raise FileNotFoundError(genes)
            out.mkdir(parents=True,exist_ok=True)
            log_path=EXP/'logs'/f'{task}.log'; log_path.parent.mkdir(parents=True,exist_ok=True)
            log=log_path.open('w')
            env=os.environ.copy(); env['CUDA_VISIBLE_DEVICES']=str(gpu)
            cmd=[PYTHON,str(RUNNER),'--sample','GW25','--age',AGE,'--task',task,
                 '--spatial',str(spatial_path),'--genes',str(genes),'--outdir',str(out),
                 '--gpu','0','--lambda-r',str(lam),'--lambda-d','1',
                 '--density-prior','rna_count_based','--scale','true']
            p=subprocess.Popen(cmd,cwd=BASE,env=env,stdout=log,stderr=subprocess.STDOUT)
            running.append((task,p,log))
        failures=[]
        for task,p,log in running:
            code=p.wait(); log.close()
            if code:
                failures.append(f'{task}: exit {code}')
            else:
                st=json.loads((EXP/'results/GW25'/task/'status.json').read_text())
                if st.get('state')!='complete': failures.append(f'{task}: status={st.get("state")}')
        if failures: raise RuntimeError('; '.join(failures))


def main():
    EXP.mkdir(parents=True,exist_ok=True)
    s=json.loads((STAGE1/'status.json').read_text())
    if s.get('state')!='complete' or float(s.get('lambda_r',-1))!=0.02:
        raise RuntimeError(f'Unexpected Stage-1 result: {s}')
    raw=ad.read_h5ad(SPATIAL)
    spots=pd.Index(raw.obs_names.astype(str))
    parent=labels(STAGE1/'top1_labels.csv').reindex(spots)
    if parent.isna().any(): raise RuntimeError('Stage-1 labels do not cover all GW25 spots')
    if len(parent)!=78548: raise RuntimeError(f'Expected 78,548 spots, found {len(parent)}')
    if not RUNNER.is_file(): raise FileNotFoundError(RUNNER)

    subsets={}
    for task in ['stage2_progenitor_RGC_IPC','stage2_neuron_LGE_MGE_CGE']:
        branch=TASKS[task]['parent']
        out=EXP/'intermediate'/f'{branch.lower()}_spots.h5ad'
        out.parent.mkdir(parents=True,exist_ok=True)
        if not out.exists():
            keep=parent.to_numpy()==branch
            if not keep.any(): raise RuntimeError(f'No {branch} spots')
            raw[keep].copy().write_h5ad(out)
        subsets[task]=out
    run_batch([(t,subsets[t],TASKS[t]['lambda_r']) for t in ['stage2_progenitor_RGC_IPC','stage2_neuron_LGE_MGE_CGE']])

    neuron_spatial=ad.read_h5ad(subsets['stage2_neuron_LGE_MGE_CGE'])
    neuron=labels(EXP/'results/GW25/stage2_neuron_LGE_MGE_CGE/top1_labels.csv').reindex(neuron_spatial.obs_names.astype(str))
    if neuron.isna().any(): raise RuntimeError('Neuron branch labels do not cover the Neuron spots')
    lge_path=EXP/'intermediate/LGE_spots.h5ad'
    if not lge_path.exists():
        keep=neuron.to_numpy()=='LGE'
        if not keep.any(): raise RuntimeError('No LGE spots after stage 2')
        neuron_spatial[keep].copy().write_h5ad(lge_path)
    run_batch([('stage3_LGE_MSN_IN',lge_path,TASKS['stage3_LGE_MSN_IN']['lambda_r'])])

    prog=labels(EXP/'results/GW25/stage2_progenitor_RGC_IPC/top1_labels.csv')
    neuron=labels(EXP/'results/GW25/stage2_neuron_LGE_MGE_CGE/top1_labels.csv')
    msn_in=labels(EXP/'results/GW25/stage3_LGE_MSN_IN/top1_labels.csv')
    stage2=pd.Series('Others',index=spots,dtype=object)
    pspots=spots[parent.to_numpy()=='Progenitor']; nspots=spots[parent.to_numpy()=='Neuron']
    stage2.loc[pspots]=prog.reindex(pspots).to_numpy()
    stage2.loc[nspots]=neuron.reindex(nspots).to_numpy()
    final=stage2.copy(); lge_spots=spots[stage2.to_numpy()=='LGE']
    final.loc[lge_spots]=msn_in.reindex(lge_spots).to_numpy()
    if stage2.isna().any() or final.isna().any(): raise RuntimeError('Unassigned spots in assembled cascade')
    result=EXP/'results/GW25/hierarchical_final'; result.mkdir(parents=True,exist_ok=True)
    pd.DataFrame({'stage1_parent':parent.to_numpy(),'stage2_combined':stage2.to_numpy(),
                  'final_label':final.to_numpy()},index=spots).rename_axis('spot').to_csv(result/'hierarchical_labels.csv')
    rows=[]
    for level,series in [('L0.5_parent',parent),('stage2_combined',stage2),('final',final)]:
        counts=series.value_counts()
        for ct,n in counts.items(): rows.append({'level':level,'cell_type':ct,'count':int(n),'fraction':n/len(spots)})
    pd.DataFrame(rows).to_csv(result/'composition.csv',index=False)
    branch_rows=[]
    for task in TASKS:
        comp=pd.read_csv(EXP/'results/GW25'/task/'composition.csv',index_col=0)
        for ct,r in comp.iterrows():
            branch_rows.append({'task':task,'cell_type':ct,'reference_fraction':r.reference_fraction,
                                'soft_fraction':r.soft_fraction,'top1_fraction':r.top1_fraction})
    pd.DataFrame(branch_rows).to_csv(result/'branch_compositions.csv',index=False)
    summary={'state':'complete','sample':'GW25','reference_age':'GW26',
             'stage1_source':str(STAGE1/'top1_labels.csv'),'top1_cascade':True,
             'downstream_lambda_r':{k:v['lambda_r'] for k,v in TASKS.items()},
             'parent_counts':{str(k):int(v) for k,v in parent.value_counts().items()},
             'stage2_counts':{str(k):int(v) for k,v in stage2.value_counts().items()},
             'final_counts':{str(k):int(v) for k,v in final.value_counts().items()},'spots':len(spots)}
    (result/'status.json').write_text(json.dumps(summary,indent=2))
    print(json.dumps(summary,indent=2),flush=True)

if __name__=='__main__': main()