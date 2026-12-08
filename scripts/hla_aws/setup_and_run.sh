#!/usr/bin/env bash
# Bootstrap a fresh Ubuntu EC2 instance and run the HLA typing.
# Run from inside the hla_aws directory:
#   bash setup_and_run.sh verify     4 jobs with known answers
#   bash setup_and_run.sh full       all jobs (resumable)
#   bash setup_and_run.sh auto       verify, then full only if verify passes
set -euo pipefail
cd "$(dirname "$0")"
MODE="${1:-verify}"
export THREADS="${THREADS:-2}"
WORKERS="${WORKERS:-$(( $(nproc) / THREADS ))}"
T1K_COMMIT=9f09f4dccee4e7501b98a4e822943c0fb26a4e25

if ! command -v samtools >/dev/null || [ ! -x T1K/genotyper ]; then
  echo "== installing dependencies =="
  sudo apt-get update -qq
  sudo apt-get install -y -qq build-essential zlib1g-dev libncurses-dev samtools git curl tmux python3 >/dev/null
  if [ ! -x T1K/genotyper ]; then
    rm -rf T1K && git clone -q https://github.com/mourisl/T1K.git && (cd T1K && git checkout -q "$T1K_COMMIT" && make >make.log 2>&1)
  fi
fi
[ -x T1K/genotyper ] || { echo "ERROR: T1K did not build, see T1K/make.log"; exit 1; }
# The allele reference is shipped with this folder (built on the laptop), so every run uses the same one.
for k in rna dna; do [ -f hlaidx/hlaidx_${k}_seq.fa ] || gunzip -k hlaidx/hlaidx_${k}_seq.fa.gz; done

# CRAM files need the reference sequence of each contig they are read from. Fetch them once, before the
# parallel run, so the workers do not all ask the public sequence server at the same time.
if [ ! -f ref/.warm ]; then
  echo "== fetching reference sequences for the HLA region =="
  mkdir -p ref/hts-ref
  python3 - <<'PY'
import json, os, subprocess, urllib.request, time
jobs = json.load(open('jobs_all.json')); j = next(x for x in jobs if x['kind'] == 'dna' and x['url'].endswith('.cram'))
subprocess.run(f'curl -sS --retry 5 -o ref/first.idx "{j["idx"]}"', shell=True, check=True)
hdr = subprocess.run(f'samtools view -H -X "{j["url"]}" ref/first.idx', shell=True, capture_output=True, text=True).stdout
want = {r.split(':')[0] if r.startswith('chr6:') else r for r in open('regions.txt').read().split()}
n = 0
for l in hdr.split('\n'):
    if not l.startswith('@SQ'): continue
    f = dict(x.split(':', 1) for x in l.split('\t')[1:] if ':' in x)
    if f.get('SN') not in want or 'M5' not in f: continue
    m = f['M5']; p = f'ref/hts-ref/{m[:2]}/{m[2:4]}/{m[4:]}'
    if os.path.exists(p): continue
    os.makedirs(os.path.dirname(p), exist_ok=True)
    for k in range(5):
        try:
            open(p + '.part', 'wb').write(urllib.request.urlopen('https://www.ebi.ac.uk/ena/cram/md5/' + m, timeout=600).read()); os.replace(p + '.part', p); n += 1; break
        except Exception as e:
            if k == 4: print('could not fetch', f['SN'], e)
            time.sleep(3 * (k + 1))
print('fetched', n, 'reference sequences')
PY
  touch ref/.warm
fi

if [ "$MODE" = "auto" ]; then
  echo "== auto: verify, then full only if verify passes =="
  bash "$0" verify 2>&1 | tee verify.log
  if grep -q "VERIFIED" verify.log; then echo; echo "== verify passed, starting the full run =="; exec bash "$0" full
  else echo; echo "== VERIFY DID NOT PASS - full run NOT started; read verify.log =="; exit 1; fi
fi

case "$MODE" in
  verify) python3 hla_run.py jobs_verify.json "$WORKERS"; python3 verify.py ;;
  full)   python3 hla_run.py jobs_all.json "$WORKERS"
          tar czf hla_results.tar.gz results
          echo; echo "== finished: $(ls results/*.tsv | wc -l) result tables, packed in hla_results.tar.gz ==" ;;
  *) echo "usage: bash setup_and_run.sh [verify|full|auto]"; exit 1 ;;
esac
