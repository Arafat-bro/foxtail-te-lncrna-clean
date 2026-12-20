#!/usr/bin/env python3
"""Merge per-sample combined featureCounts files into matrices.

Usage: build_combined_matrices.py --samples config/samples.csv \
  --counts-dir fullcounts_jg21_output --counts-dir fullcounts_rdm12_output \
  --outdir counts_matrices_full
Fails loudly if any sample/set missing or row counts differ.
"""
import argparse, csv, glob, os, sys

p = argparse.ArgumentParser()
p.add_argument('--samples', required=True)
p.add_argument('--counts-dir', action='append', required=True)
p.add_argument('--outdir', required=True)
a = p.parse_args()

samples = [r['sample_id'] for r in csv.DictReader(open(a.samples))]
assert len(samples) == 24
SETS = {'combined_tx': 37851, 'combined_gene': 28908, 'combined_tx_frac': 37851}
os.makedirs(a.outdir, exist_ok=True)

def find(label, sample):
    hits = []
    for d in a.counts_dir:
        hits += glob.glob(os.path.join(d, '**', f'{label}__{sample}.txt'), recursive=True)
    hits = [h for h in hits if os.path.isfile(h)]
    if len(hits) != 1:
        sys.exit(f'{label} {sample}: expected 1 file, found {hits}')
    return hits[0]

qc = []
for label, expected in SETS.items():
    per = {}
    order = None
    for s in samples:
        path = find(label, s)
        rows = {}
        for line in open(path):
            if line.startswith('#') or line.startswith('Geneid'):
                continue
            f = line.rstrip('\n').split('\t')
            rows[f[0]] = float(f[6])
        if len(rows) != expected:
            sys.exit(f'{label} {s}: {len(rows)} rows, expected {expected}')
        if order is None:
            order = list(rows)
        elif set(order) != set(rows):
            sys.exit(f'{label} {s}: feature set differs')
        per[s] = rows
        summ = path + '.summary'
        if os.path.exists(summ):
            for line in open(summ):
                f = line.rstrip('\n').split('\t')
                if len(f) == 2 and f[0] != 'Status':
                    qc.append([label, s, f[0], f[1]])
    out = os.path.join(a.outdir, f'{label}_matrix.tsv')
    with open(out, 'w', newline='') as fh:
        w = csv.writer(fh, delimiter='\t')
        w.writerow(['transcript_id'] + samples)
        for tid in order:
            w.writerow([tid] + [per[s][tid] for s in samples])
    print(out, len(order), 'x', len(samples))

with open(os.path.join(a.outdir, 'assignment_qc_full.tsv'), 'w', newline='') as fh:
    w = csv.writer(fh, delimiter='\t')
    w.writerow(['set', 'sample_id', 'status', 'read_pairs'])
    w.writerows(qc)
print('assignment QC rows', len(qc))
