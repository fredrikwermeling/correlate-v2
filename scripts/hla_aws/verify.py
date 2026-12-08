"""Check the verify jobs against the calls made on the laptop (which match the published types)."""
import json, os, sys
H = os.path.dirname(os.path.abspath(__file__))
exp = json.load(open(H + '/expected_verify.json')); bad = 0
for tag, want in exp.items():
    p = f'{H}/results/{tag}.tsv'
    if not os.path.exists(p): print('MISSING', tag); bad += 1; continue
    got = {}
    for l in open(p):
        f = l.rstrip('\n').split('\t'); g = f[0].replace('HLA-', '')
        if g in want:
            got[g] = sorted({':'.join(f[i].split(',')[0].split('*')[1].split(':')[:2]) for i in (2, 5) if len(f) > i + 2 and f[i] != '.' and int(f[i + 2]) >= 10})
    for g in want:
        if got.get(g) != want[g]: print('DIFF', tag, g, 'expected', want[g], 'got', got.get(g)); bad += 1
print('VERIFIED - the cloud run reproduces the laptop calls' if not bad else f'MISMATCH in {bad} places - do not start the full run')
