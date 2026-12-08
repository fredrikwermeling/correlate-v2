#!/usr/bin/env python3
"""Turn the T1K result tables into web_data/hla_types.json for the app.

Usage:  python3 build_web_data.py RESULTS_DIR [OUT.json] [--partial]

RESULTS_DIR holds <model>_<rna|dna>.tsv (hla_run.py). Per cell line and gene the file keeps the alleles
called from RNA ("r") and from DNA ("d") at two-field resolution, each list sorted. A call needs quality
MIN_Q or more. When T1K lists several equally supported alleles for one call, the first is kept; if they
differ at two-field level the gene is listed under "amb" for that source.
"""
import glob, json, os, sys
from datetime import date

GENES = ['A', 'B', 'C', 'DRB1', 'DQA1', 'DQB1', 'DPA1', 'DPB1']
MIN_Q = 10


def two(a):
    return ':'.join(a.split('*')[1].split(':')[:2])


def read(tsv):
    calls, amb = {}, []
    for l in open(tsv):
        f = l.rstrip('\n').split('\t'); g = f[0].replace('HLA-', '')
        if g not in GENES: continue
        al = []
        for i in (2, 5):
            if len(f) > i + 2 and f[i] != '.' and int(f[i + 2]) >= MIN_Q:
                opts = {two(x) for x in f[i].split(',')}
                if len(opts) > 1 and g not in amb: amb.append(g)
                al.append(two(f[i].split(',')[0]))
        if al: calls[g] = sorted(set(al))
    return calls, amb


def main():
    partial = '--partial' in sys.argv
    if partial: sys.argv.remove('--partial')
    src = sys.argv[1]
    out = sys.argv[2] if len(sys.argv) > 2 else os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..', 'web_data', 'hla_types.json')
    by = {}
    for tsv in sorted(glob.glob(os.path.join(src, 'ACH-*_*.tsv'))):
        mid, kind = os.path.basename(tsv)[:-4].split('_')
        calls, amb = read(tsv)
        if not calls: continue
        e = by.setdefault(mid, {}); e[kind[0]] = calls
        if amb: e.setdefault('amb', {})[kind[0]] = amb
    n = {k: sum(1 for e in by.values() if k in e) for k in 'rd'}
    data = {
        '_description': 'HLA class I and class II alleles of the cell lines, typed for Correlate from the public DepMap CCLE reads of the HLA region with T1K. Per cell line: r = alleles called from RNA-seq, d = from DNA (WGS or WES), per gene at two-field resolution (A: ["02:01", "03:01"] means A*02:01 and A*03:01). One allele listed = one allele observed (homozygous, or one haplotype lost or not expressed). amb = genes where equally supported alleles differed at two-field level; the first is listed.',
        'source': 'DepMap CCLE read files (s3://depmap-omics-ccle); T1K commit 9f09f4d; IPD-IMGT/HLA release 3.66.0',
        'built': date.today().isoformat(), 'minQuality': MIN_Q, 'genes': GENES, 'nRna': n['r'], 'nDna': n['d'], 'byCellLine': by,
    }
    if partial: data['partial'] = True      # the run is still going; the app says so
    json.dump(data, open(out, 'w'), separators=(',', ':'))
    print(f'{len(by)} cell lines (RNA {n["r"]}, DNA {n["d"]}) -> {out}, {os.path.getsize(out) / 1024:.0f} KB')


if __name__ == '__main__':
    main()
