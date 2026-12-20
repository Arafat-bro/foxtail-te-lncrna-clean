#!/usr/bin/env python3
"""Build combined full-transcriptome GTF for recount.

Reference protein-coding transcripts (XM_/NM_ accessions) are extracted
from the Stage A StringTie merged GTF, which was guided by the NCBI
GCF_000263155.2 annotation GTF; their gene_id is rewritten from the
StringTie MSTRG grouping to the NCBI LOC gene_name so gene-level
counting (-g gene_id) groups by annotated gene. Broader lncRNA
transcripts (2,090, incl. TE-lncRNA 334) are appended unchanged.
"""
import re, collections, os, sys

BASE = os.path.expanduser('.')
MERGED = os.path.join(BASE, 'runs/final-merge/stageA_output/assembly/merged.gtf')
LNC = os.path.join(BASE, 'runs/final-merge/stageA_output/lncrna/lncrna_cpc2_feelnc.gtf')
OUT = os.path.join(BASE, 'runs/final-merge/prep/combined_transcriptome.gtf')
LOG = os.path.join(BASE, 'runs/final-merge/prep/combined_transcriptome_build.log')

def attr(s, key):
    m = re.search(rf'{key} "([^"]+)"', s)
    return m.group(1) if m else None

# decide reference protein-coding transcript ids
ref_tx = {}
for line in open(MERGED):
    if line.startswith('#'):
        continue
    f = line.rstrip('\n').split('\t')
    if len(f) < 9 or f[2] != 'transcript':
        continue
    tid = attr(f[8], 'transcript_id')
    if tid and re.match(r'rna-(XM|NM)_', tid):
        ref_tx[tid] = attr(f[8], 'gene_name') or attr(f[8], 'ref_gene_id')

lnc_tx = set()
for line in open(LNC):
    f = line.rstrip('\n').split('\t')
    if len(f) >= 9 and f[2] == 'transcript':
        lnc_tx.add(attr(f[8], 'transcript_id'))

collision = set(ref_tx) & lnc_tx
assert not collision, f'transcript_id collision: {collision}'
assert len(lnc_tx) == 2090, len(lnc_tx)

out_lines = []
chroms = collections.Counter()
ref_genes = set()
for line in open(MERGED):
    if line.startswith('#'):
        continue
    f = line.rstrip('\n').split('\t')
    if len(f) < 9:
        continue
    tid = attr(f[8], 'transcript_id')
    if tid in ref_tx:
        loc = ref_tx[tid].replace('gene-', '')
        ref_genes.add(loc)
        f[8] = re.sub(r'gene_id "[^"]+"', f'gene_id "{loc}"', f[8], count=1)
        if 'transcript_biotype' not in f[8]:
            f[8] = f[8].rstrip() + ' transcript_biotype "protein_coding";'
        out_lines.append('\t'.join(f) + '\n')
        if f[2] == 'transcript':
            chroms[f[0]] += 1

lnc_genes = set()
for line in open(LNC):
    f = line.rstrip('\n').split('\t')
    if len(f) < 9:
        continue
    if 'transcript_biotype' not in f[8]:
        f[8] = f[8].rstrip() + ' transcript_biotype "lncRNA";'
    out_lines.append('\t'.join(f) + '\n')
    if f[2] == 'transcript':
        chroms[f[0]] += 1
        lnc_genes.add(attr(f[8], 'gene_id'))

with open(OUT, 'w') as fh:
    fh.write('# Combined full-transcriptome GTF: NCBI GCF_000263155.2 protein-coding (XM/NM, from Stage A merged GTF) + broader CPC2/FEELnc lncRNA\n')
    fh.writelines(out_lines)

# verify
tx = set(); genes = set()
for line in open(OUT):
    if line.startswith('#'):
        continue
    f = line.rstrip('\n').split('\t')
    if f[2] == 'transcript':
        tx.add(attr(f[8], 'transcript_id')); genes.add(attr(f[8], 'gene_id'))
assert len(tx) == len(ref_tx) + len(lnc_tx), (len(tx), len(ref_tx), len(lnc_tx))

log = [
    'Combined transcriptome GTF build, 19 Dec 2026',
    f'reference protein-coding transcripts (XM/NM): {len(ref_tx)}',
    f'reference protein-coding genes (LOC): {len(ref_genes)}',
    f'broader lncRNA transcripts: {len(lnc_tx)}',
    f'broader lncRNA genes (MSTRG): {len(lnc_genes)}',
    f'total transcripts: {len(tx)}',
    f'total genes: {len(genes)}',
    f'transcript_id collisions: {len(collision)}',
    f'chromosomes/scaffolds with transcripts: {len(chroms)}',
    'chromosome transcript counts: ' + ', '.join(f'{c}={n}' for c, n in sorted(chroms.items())),
    f'output: {OUT} ({os.path.getsize(OUT)} bytes)',
    'gene_id: LOC for protein-coding, MSTRG for lncRNA; transcript_biotype added',
]
open(LOG, 'w').write('\n'.join(log) + '\n')
print('\n'.join(log))
