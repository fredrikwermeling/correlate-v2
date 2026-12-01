"""
Whole-transcriptome identity check -> web_data/transcriptome_identity.json

For every CRISPR-cohort cell line with mRNA data: its five most similar cell
lines by whole-transcriptome profile, and whether any of them shares its
tissue (Oncotree lineage). Cell lines from the same patient (DepMap
PatientID) are never counted as neighbors, so a parental line and its
derivatives cannot vouch for each other.

Profile: the 5,000 most variable genes (log2 TPM+1), z-scored per gene;
similarity is the Pearson r between two cell lines' profiles. Tested
against 1,000 / 3,000 / 10,000 genes and Spearman: all within 1 point.

Status:
  match      2 or more of the 5 nearest share its tissue
  mixed      exactly 1 does, and 3 or more share one other tissue
  other      none does, although the cell line's own subtype normally looks
             like its tissue: at least 10 other cell lines of the subtype
             (same lineage and primary disease) and at most 15% of them
             without a same-tissue neighbor. These are the ones worth a mark.
  sub        none does, but that says little about this cell line: either
             many cell lines of its subtype are the same (why: 'common', e.g.
             cutaneous squamous lines resemble head and neck squamous lines)
             or the subtype has too few cell lines to judge (why: 'few'),
             or at least 3 of the 5 nearest are the same kind of cancer in
             another organ (why: 'kind', e.g. a lung squamous line nearest
             to head and neck squamous lines), which is not a wrong label,
             or cell lines of its own subtype are nearly as similar as the
             nearest ones (why: 'near': the 5th nearest overall beats the
             mean of its five best own-subtype matches by under 0.10 in r),
             so it is in a crowded neighborhood rather than out of place.
             Carries peers / peersApart.
  unchecked  tissue Unknown / Other, or fewer than 5 cell lines with mRNA

Run: python3 scripts/build_transcriptome_identity.py
"""
import csv
import json
import os
import sys
from collections import Counter

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from matrix_io import read_float  # noqa: E402

W = os.path.join(HERE, '..', 'web_data')
N_GENES, K = 5000, 5
MIN_PEERS, MAX_APART = 10, 0.15
MIN_GAP = 0.10
# Kinds of cancer that recur across organs, read from the disease names.
KINDS = [('Squamous Cell Carcinoma', 'squamous'), ('Adenocarcinoma', 'adenocarcinoma'), ('Melanoma', 'melanoma'),
         ('Neuroendocrine', 'neuroendocrine'), ('Small Cell Lung', 'neuroendocrine'), ('Sarcoma', 'sarcoma'),
         ('Glioma', 'glioma'), ('Glioblastoma', 'glioma'), ('Lymphoma', 'lymphoma'), ('Leukemia', 'leukemia'),
         ('Neuroblastoma', 'neuroblastoma'), ('Mesothelioma', 'mesothelioma'), ('Urothelial', 'urothelial'),
         ('Hepatocellular', 'hepatocellular'), ('Renal Cell', 'renal cell')]


def main():
    em = json.load(open(os.path.join(W, 'expression_metadata.json')))
    md = json.load(open(os.path.join(W, 'metadata.json')))
    cm = json.load(open(os.path.join(W, 'cellLineMetadata.json')))
    X = read_float(os.path.join(W, 'expression.bin.gz'), em)
    ecol = {c: i for i, c in enumerate(em['cellLines'])}
    ids = [c for c in md['cellLines'] if c in ecol]
    lin = [cm['lineage'].get(c) or 'Unknown' for c in ids]
    sub = [cm['primaryDisease'].get(c) or '' for c in ids]

    def kind(c):
        text = f"{cm['primaryDisease'].get(c) or ''} | {cm['oncotreeSubtype'].get(c) or ''}"
        return next((k for w, k in KINDS if w in text), None)
    kinds = {c: kind(c) for c in ids}
    patient = {r['ModelID']: r['PatientID'] for r in csv.DictReader(open(os.path.join(HERE, 'Model_25Q3.csv')))}

    A = np.nan_to_num(X[:, [ecol[c] for c in ids]].T.astype(np.float64))
    top = np.argsort(-A.var(0))[:N_GENES]
    B = A[:, top]
    B = (B - B.mean(0)) / (B.std(0) + 1e-9)
    B -= B.mean(1, keepdims=True)
    B /= np.linalg.norm(B, axis=1, keepdims=True)
    S = B @ B.T
    P = np.array([patient.get(c) or c for c in ids])
    S[P[:, None] == P[None, :]] = -9  # self and same-patient lines
    nn = np.argsort(-S, 1)[:, :K]

    count = Counter(lin)
    out, tally = {}, Counter()
    for i, c in enumerate(ids):
        near = [ids[j] for j in nn[i]]
        tis = Counter(lin[j] for j in nn[i])
        own = tis.get(lin[i], 0)
        like, likeN = next(((t, n) for t, n in tis.most_common() if t != lin[i]), (None, 0))
        if lin[i] in ('Unknown', 'Other') or count[lin[i]] < 5:
            s = 'unchecked'
        elif own >= 2:
            s = 'match'
        elif own == 1:
            s = 'mixed' if likeN >= 3 else 'match'
        else:
            s = 'other'
        tally[s] += 1
        out[c] = {'s': s, 'nn': [[near[k], round(float(S[i, nn[i][k]]), 3)] for k in range(K)]}
        if s in ('mixed', 'other'):
            out[c]['like'] = like

    # Second pass: a cell line with no same-tissue neighbor is only marked
    # when its subtype's other cell lines do look like their tissue.
    group = {}
    for i, c in enumerate(ids):
        group.setdefault((lin[i], sub[i]), []).append(c)
    first = {c: out[c]['s'] for c in ids}
    for i, c in enumerate(ids):
        if first[c] != 'other':
            continue
        peers = [x for x in group[(lin[i], sub[i])] if x != c and (patient.get(x) or x) != (patient.get(c) or c)]
        apart = sum(1 for x in peers if first[x] == 'other')
        out[c]['peers'], out[c]['peersApart'] = len(peers), apart
        same_kind = kinds[c] and sum(1 for j in nn[i] if kinds[ids[j]] == kinds[c]) >= 3
        pj = [j for j in range(len(ids)) if lin[j] == lin[i] and sub[j] == sub[i] and P[j] != P[i]]
        own5 = float(np.sort(S[i, pj])[::-1][:5].mean()) if pj else float('nan')
        gap = float(S[i, nn[i][K - 1]]) - own5
        if pj:
            out[c]['gap'] = round(gap, 2)
        if same_kind:
            out[c]['s'], out[c]['why'] = 'sub', 'kind'
        elif len(peers) < MIN_PEERS:
            out[c]['s'], out[c]['why'] = 'sub', 'few'
        elif apart / len(peers) > MAX_APART:
            out[c]['s'], out[c]['why'] = 'sub', 'common'
        elif gap < MIN_GAP:
            out[c]['s'], out[c]['why'] = 'sub', 'near'
        else:
            continue
        tally['other'] -= 1
        tally['sub'] += 1

    checked = sum(v for k, v in tally.items() if k != 'unchecked')
    res = {
        '_description': 'Whole-transcriptome identity check: for each CRISPR-cohort cell line with mRNA data, its five most similar cell lines (Pearson r over the 5,000 most variable genes, z-scored; cell lines from the same patient excluded) and whether they share its tissue. s: match (2+ of 5 share its tissue), mixed (1 does and 3+ share another tissue), other (none does, although at least 10 other cell lines of its subtype exist and at most 15% of them are the same: the cell line stands apart from its own type), sub (none does, but many cell lines of its subtype are the same, why common, or the subtype is too small to judge, why few, or its nearest cell lines are the same kind of cancer in another organ, why kind, or cell lines of its own subtype are nearly as similar as the nearest ones, why near; says little about this cell line). A marked cell line (other) is therefore clearly more similar to other cancers than to its own subtype: gap is the Pearson r of its 5th nearest cell line minus the mean r of its five best own-subtype matches, at least 0.10, unchecked (tissue Unknown/Other or under 5 cell lines). like: the other tissue it most resembles. peers / peersApart: other cell lines of the same subtype, and how many of those have no same-tissue neighbor either.',
        'source': 'DepMap 26Q1 OmicsExpressionTPMLogp1; patient IDs from the DepMap Model table',
        'genes': N_GENES, 'k': K,
        'counts': dict(tally),
        'cohortOwnTissueRate': round((tally['match'] + tally['mixed']) / checked, 4),
        'minPeers': MIN_PEERS, 'maxApart': MAX_APART,
        'byCellLine': out,
    }
    json.dump(res, open(os.path.join(W, 'transcriptome_identity.json'), 'w'), separators=(',', ':'))
    print(dict(tally), res['cohortOwnTissueRate'])


if __name__ == '__main__':
    main()
