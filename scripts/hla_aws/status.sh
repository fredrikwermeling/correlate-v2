#!/usr/bin/env bash
# Is the run alive, and how far along? Only reads, safe to run at any time.
cd "$(dirname "$0")"
echo "=========== HLA run status  $(date -u '+%Y-%m-%d %H:%M UTC') ==========="
if pgrep -f hla_run.py >/dev/null; then echo "PROCESS : running"; else echo "PROCESS : not running (finished, or never started)"; fi
python3 - <<'PY'
import json, os, glob
tot = len(json.load(open('jobs_all.json'))); done = len(glob.glob('results/ACH-*.tsv'))
rows = [json.loads(l) for l in open('results/log.jsonl')] if os.path.exists('results/log.jsonl') else []
ok = [r for r in rows if not r.get('error')]; err = {(r['model_id'], r['kind']) for r in rows if r.get('error')} - {(r['model_id'], r['kind']) for r in ok}
print(f'RESULTS : {done} of {tot} jobs done, {len(err)} failed so far (failed jobs are retried when the run is started again)')
if ok:
    per = sum(r['seconds'] for r in ok) / len(ok); w = max(1, (os.cpu_count() or 4) // int(os.environ.get('THREADS', 2)))
    print(f'          mean {per:.0f} s per job, {w} at a time -> about {(tot - done) * per / w / 3600:.1f} h remaining')
if err: print('          e.g.', next(r for r in rows if r.get('error'))['error'][:120])
PY
df -h . | tail -1 | awk '{print "DISK    : " $4 " free"}'
echo "=================================================================="
