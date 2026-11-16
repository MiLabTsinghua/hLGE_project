#!/usr/bin/env python3
"""Build inherited spot gates for the GW17 hierarchical Tangram cascade."""
import argparse
from pathlib import Path
import pandas as pd

p = argparse.ArgumentParser()
p.add_argument('--stage1-labels', required=True)
p.add_argument('--stage2-neuron-labels')
p.add_argument('--outdir', required=True)
a = p.parse_args()
out = Path(a.outdir); out.mkdir(parents=True, exist_ok=True)
parent = pd.read_csv(a.stage1_labels, dtype={'spot': str})
for label, name in [('Progenitor', 'progenitor_spots.csv'), ('Neuron', 'neuron_spots.csv')]:
    parent.loc[parent['label'].astype(str) == label, ['spot']].to_csv(out / name, index=False)
if a.stage2_neuron_labels:
    stage2 = pd.read_csv(a.stage2_neuron_labels, dtype={'spot': str})
    stage2.loc[stage2['label'].astype(str) == 'LGE', ['spot']].to_csv(out / 'LGE_spots.csv', index=False)
