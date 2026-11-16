# GW25 cascade continued from L0.5 lambda_r=0.02

This isolated run starts from the completed GW25 Stage-1 Top1 labels at lambda_r=0.02 and continues the age-matched GW26 hierarchy. All branch labels come directly from Tangram Top1 scores; there was no post-mapping relabeling or proportion correction.

## Parameters

- Stage 1 parent source: `tangram_gw25_stage1_bold_sweep_20261104/results/lambda_r_0.02/GW25`.
- Progenitor → RGC/IPC: 300 genes, `lambda_r=0`.
- Neuron → LGE/MGE/CGE: 437 genes, GW25-selected `lambda_r=0.01`.
- LGE → MSN/IN: 300 genes, `lambda_r=0.05`.
- All downstream runs: cluster mode, `scale=True`, `density_prior=rna_count_based`, effective `lambda_d=1`, `lambda_g1=1`, `lambda_g2=0`, 1,000 epochs, seed 20260922.

## Results

There are 78,548 GW25 spots. The first level now gives Progenitor 6,863 (8.74%), Neuron 66,155 (84.22%), and Others 5,530 (7.04%). The matched GW26 single-cell fractions are 8.98%, 82.73%, and 8.28% respectively.

| Level / label | Spots | Fraction of all spots | Branch Top1 fraction | GW26 reference fraction in branch |
|---|---:|---:|---:|---:|
| Progenitor | 6,863 | 8.74% | — | 8.98% of all reference cells |
| Neuron | 66,155 | 84.22% | — | 82.73% of all reference cells |
| Others | 5,530 | 7.04% | — | 8.28% of all reference cells |
| RGC | 2,451 | 3.12% | 35.71% of Progenitor | 39.35% |
| IPC | 4,412 | 5.62% | 64.29% of Progenitor | 60.65% |
| LGE | 24,708 | 31.46% | 37.35% of Neuron | 28.79% |
| MGE | 36,049 | 45.89% | 54.49% of Neuron | 62.19% |
| CGE | 5,398 | 6.87% | 8.16% of Neuron | 9.02% |
| MSN | 20,576 | 26.20% | 83.28% of LGE | 82.20% |
| IN | 4,132 | 5.26% | 16.72% of LGE | 17.80% |

The L0.5 fractions now closely match the GW26 reference. Progenitor-to-RGC/IPC and LGE-to-MSN/IN splits are also reasonably close. The largest downstream difference is the Neuron split: LGE is 37.35% of the Neuron branch versus 28.79% in the reference, while MGE is 54.49% versus 62.19%. Thus the first-level proportion match does not make the full seven-label composition match automatically.

## Files

- `figures/GW25_lambda_r002_all_levels.png/.pdf`: L0.5, Stage 2, and final hierarchy spatial maps.
- `figures/GW25_lambda_r002_4plus1.png/.pdf`: separate RGC, IPC, MSN, IN maps plus their merged map.
- `results/GW25/hierarchical_final/composition.csv`: overall spot counts/fractions by level.
- `results/GW25/hierarchical_final/branch_compositions.csv`: branch soft and Top1 proportions versus reference.
- `results/GW25/hierarchical_final/hierarchical_labels.csv`: per-spot cascade labels.
- `code/continue_gw25_from_lambda_r002.py`, `code/run_tangram_task.py`, and `code/plot_gw25_lambda_r002_cascade.py`: reproducible code.

Large mapping matrices and AnnData outputs remain on the analysis server at `/home/cyf/LGE_review/ST/tangram_gw25_lambda_r002_downstream_20261104/`.