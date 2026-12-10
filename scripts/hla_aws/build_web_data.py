#!/usr/bin/env python3
"""Turn the T1K result tables into web_data/hla_types.json for the app.

Usage:  python3 build_web_data.py RESULTS_DIR [OUT.json] [--partial]

RESULTS_DIR holds <model>_<rna|dna>.tsv (hla_run.py). Per cell line and gene the file keeps the alleles
called from RNA ("r") and from DNA ("d") at two-field resolution, each list sorted. A call needs quality
MIN_Q or more. When T1K lists several equally supported alleles for one call, the first is kept; if they
differ at two-field level the gene is listed under "amb" for that source.

Rare alleles. T1K sometimes picks a rarely seen allele that differs by a base or two from a common one
(B*35:429 for B*35:01). An allele counts as rare when its second field is 100 or more or it carries an
expression suffix (N, Q, L ...). It is replaced by the nearest common allele of the same gene (second field
below 100, called in at least MIN_COMMON cell lines of this run) when their coding sequences differ by at
most MAX_DIST bases; "adj" then records what was typed ({source: {gene: {reported: typed}}}), and "merged"
lists the genes where that left one allele where two were typed. A rare allele
further than that from every common one is kept as typed and its gene listed under "rare".
"""
import difflib, glob, gzip, json, os, re, sys
from datetime import date

GENES = ['A', 'B', 'C', 'DRB1', 'DQA1', 'DQB1', 'DPA1', 'DPB1']
MIN_Q = 10
MIN_COMMON = 5
MAX_DIST = 3
HERE = os.path.dirname(os.path.abspath(__file__))


def is_rare(al):
    m = re.match(r'^\d+:(\d+)([A-Z]?)$', al)
    return (not m) or int(m.group(1)) >= 100 or bool(m.group(2))


def load_seqs():
    """Coding sequence of the first listed allele of every two-field type."""
    f = os.path.join(HERE, 'hlaidx', 'hlaidx_rna_seq.fa')
    fh = open(f) if os.path.exists(f) else gzip.open(f + '.gz', 'rt')
    seqs, name = {}, None
    for l in fh:
        if l[0] == '>':
            g, _, rest = l[1:].split()[0].partition('*')
            g = g.replace('HLA-', ''); two = ':'.join(rest.split(':')[:2])
            name = (g, two) if g in GENES and (g, two) not in seqs else None
            if name: seqs[name] = []
        elif name: seqs[name].append(l.strip())
    return {k: ''.join(v) for k, v in seqs.items()}


def dist(a, b):
    if len(a) == len(b): return sum(x != y for x, y in zip(a, b))
    return round((1 - difflib.SequenceMatcher(None, a, b, autojunk=False).ratio()) * max(len(a), len(b)))


def make_nearest(by):
    """(gene, rare allele) -> (nearest common allele, bases apart) or None."""
    seqs, freq, cache = load_seqs(), {}, {}
    for e in by.values():
        for g in GENES:
            for al in set(e.get('r', {}).get(g, [])) | set(e.get('d', {}).get(g, [])): freq[(g, al)] = freq.get((g, al), 0) + 1
    def nearest(g, al):
        if (g, al) not in cache:
            s, res = seqs.get((g, al)), None
            cands = [(a, n) for (gg, a), n in freq.items() if gg == g and not is_rare(a) and n >= MIN_COMMON and (g, a) in seqs]
            if s and cands:
                best = min(cands, key=lambda c: (dist(s, seqs[(g, c[0])]), -c[1], c[0]))
                res = (best[0], dist(s, seqs[(g, best[0])]))
            cache[(g, al)] = res
        return cache[(g, al)]
    return nearest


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
    nearest, n_adj, n_far = make_nearest(by), 0, 0
    for e in by.values():
        for k in 'rd':
            for g, als in list(e.get(k, {}).items()):
                kept = []
                for al in als:
                    nr = nearest(g, al) if is_rare(al) else None
                    if nr and nr[1] <= MAX_DIST:
                        m = e.setdefault('adj', {}).setdefault(k, {}).setdefault(g, {})
                        m[nr[0]] = m[nr[0]] + ' / ' + al if nr[0] in m and al not in m[nr[0]].split(' / ') else al
                        kept.append(nr[0]); n_adj += 1
                    else:
                        kept.append(al)
                        if is_rare(al):
                            if g not in e.setdefault('rare', {}).setdefault(k, []): e['rare'][k].append(g)
                            n_far += 1
                if len(set(kept)) < len(set(als)): e.setdefault('merged', {}).setdefault(k, []).append(g)
                e[k][g] = sorted(set(kept))
    print(f'rare alleles: {n_adj} calls reported as the nearest common allele, {n_far} kept as typed')
    n = {k: sum(1 for e in by.values() if k in e) for k in 'rd'}
    data = {
        '_description': 'HLA class I and class II alleles of the cell lines, typed for Correlate from the public DepMap CCLE reads of the HLA region with T1K. Per cell line: r = alleles called from RNA-seq, d = from DNA (WGS or WES), per gene at two-field resolution (A: ["02:01", "03:01"] means A*02:01 and A*03:01). One allele listed = one allele observed (homozygous, or one haplotype lost or not expressed). amb = genes where equally supported alleles differed at two-field level; the first is listed. adj = rare alleles reported as the nearest common allele (at most 3 coding bases apart), as {source: {gene: {reported: typed}}}. merged = genes where a replacement left one allele where two were typed. rare = genes with a rare allele kept as typed because no common allele is that close; treat it as uncertain.',
        'source': 'DepMap CCLE read files (s3://depmap-omics-ccle); T1K commit 9f09f4d; IPD-IMGT/HLA release 3.66.0',
        'built': date.today().isoformat(), 'minQuality': MIN_Q, 'genes': GENES, 'nRna': n['r'], 'nDna': n['d'], 'byCellLine': by,
    }
    if partial: data['partial'] = True      # the run is still going; the app says so
    json.dump(data, open(out, 'w'), separators=(',', ':'))
    print(f'{len(by)} cell lines (RNA {n["r"]}, DNA {n["d"]}) -> {out}, {os.path.getsize(out) / 1024:.0f} KB')


if __name__ == '__main__':
    main()
