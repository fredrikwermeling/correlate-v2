#!/usr/bin/env python3
"""
Build web_data/proteins.json and add UniProt identifiers to synonyms.json, so
a protein can be typed wherever a gene can and the Gene Browser can name the
protein a gene encodes.

    python3 scripts/build_proteins.py [uniprot.tsv]

Source (downloaded when no path is given): UniProtKB, reviewed human entries
  https://rest.uniprot.org/uniprotkb/stream?query=organism_id:9606+AND+reviewed:true&fields=accession,id,gene_primary,protein_name&format=tsv

proteins.json: {GENE: [accession, entry name, recommended protein name]},
GENE being the name this app's data uses. A gene with several reviewed
entries keeps the first.

synonyms.json gains every accession (P04637) and entry name (P53_HUMAN) as a
key with "r": "p". Keys already there are left alone. Run this after
build_synonyms.py, which writes the file without them.
"""
import csv
import json
import os
import sys
import urllib.request

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
WEB = os.path.join(ROOT, 'web_data')
URL = ('https://rest.uniprot.org/uniprotkb/stream?query=organism_id:9606+AND+reviewed:true'
       '&fields=accession,id,gene_primary,protein_name&format=tsv')

if len(sys.argv) > 1:
    text = open(sys.argv[1], encoding='utf-8').read()
else:
    req = urllib.request.Request(URL, headers={'User-Agent': 'correlate-proteins/1.0'})
    text = urllib.request.urlopen(req, timeout=600).read().decode('utf-8')

data = set()
for f in ('metadata.json', 'expression_metadata.json', 'cn_metadata.json'):
    data |= {g.upper() for g in json.load(open(os.path.join(WEB, f)))['genes']}
syn_path = os.path.join(WEB, 'synonyms.json')
syn = {k: v for k, v in json.load(open(syn_path)).items() if v.get('r') != 'p'}


def to_app(sym):
    up = sym.upper()
    if up in data:
        return up
    t = (syn.get(up) or {}).get('d', '').upper()
    return t if t in data else None


def recommended(names):
    """The recommended name: everything before the first top-level ' ('."""
    depth = 0
    for i, ch in enumerate(names):
        if ch == '(':
            if depth == 0 and i and names[i - 1] == ' ':
                return names[:i - 1].strip()
            depth += 1
        elif ch == ')':
            depth = max(0, depth - 1)
    return names.strip()


proteins, added, skipped = {}, 0, 0
for row in csv.DictReader(text.splitlines(), delimiter='\t'):
    gene = to_app((row['Gene Names (primary)'] or '').split(';')[0].strip())
    if not gene:
        continue
    acc, entry = row['Entry'].strip(), row['Entry Name'].strip()
    proteins.setdefault(gene, [acc, entry, recommended(row['Protein names'])])
    for key in (acc.upper(), entry.upper()):
        if key in data or key in syn:
            skipped += 1
            continue
        syn[key] = {'d': gene, 'r': 'p'}
        added += 1

json.dump(dict(sorted(proteins.items())), open(os.path.join(WEB, 'proteins.json'), 'w'), separators=(',', ':'), ensure_ascii=False)
json.dump(dict(sorted(syn.items())), open(syn_path, 'w'), separators=(',', ':'))
print(f'proteins.json: {len(proteins)} genes; synonyms.json: {added} UniProt keys added, {skipped} left alone')
