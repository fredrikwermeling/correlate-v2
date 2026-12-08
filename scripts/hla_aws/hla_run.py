"""HLA typing of the cell lines from the public DepMap CCLE read files, one job per cell line and data type.

  python3 hla_run.py jobs_verify.json|jobs_all.json [workers]

Each job downloads only the reads of the HLA region (RNA: binary search in the unindexed BAM, rna_slice.py;
DNA: samtools with the published index), pulls the HLA reads with T1K, caps them, genotypes, and keeps the
T1K genotype table in results/<model>_<kind>.tsv plus a line in results/log.jsonl. Downloads are deleted.
Resumable: a job with a result table is skipped, a failed one is retried on the next start.
"""
import json, os, random, subprocess, sys, time
from concurrent.futures import ProcessPoolExecutor, as_completed

H = os.path.dirname(os.path.abspath(__file__))
THREADS = int(os.environ.get('THREADS', 4))
MAXPAIRS = 80_000            # HLA read pairs handed to the genotyper; more only costs time
CACHE = H + '/ref/hts-ref'
ENV = dict(os.environ, REF_CACHE=CACHE + '/%2s/%2s/%s', REF_PATH=CACHE + '/%2s/%2s/%s:https://www.ebi.ac.uk/ena/cram/md5/%s')
REGIONS = open(H + '/regions.txt').read().split()


def sh(cmd):
    return subprocess.run(cmd, shell=True, executable='/bin/bash', env=ENV, capture_output=True, text=True)


def subsample(p1, p2, n):
    a = open(p1).read().split('\n'); b = open(p2).read().split('\n'); m = len(a) // 4
    if m > n:
        keep = sorted(random.Random(1).sample(range(m), n))
        open(p1, 'w').write('\n'.join(l for i in keep for l in a[4 * i:4 * i + 4]) + '\n')
        open(p2, 'w').write('\n'.join(l for i in keep for l in b[4 * i:4 * i + 4]) + '\n')
    return m


def samtools_slice(job, pre, regions):
    idx = pre + '.idx'
    r = sh(f'curl -sS --retry 5 -o {idx} "{job["idx"]}"')
    if r.returncode: return 'index download: ' + r.stderr[-200:]
    r = sh(f'set -o pipefail; samtools view -u -X "{job["url"]}" {idx} {" ".join(regions)} | samtools collate -u -O - {pre}_col '
           f'| samtools fastq -1 {pre}_1.fq -2 {pre}_2.fq -0 /dev/null -s /dev/null -n -')
    if r.returncode or not os.path.exists(pre + '_1.fq') or not os.path.getsize(pre + '_1.fq'):
        return 'slice: ' + r.stderr[-300:]
    return None


def run(job):
    mid, kind = job['model_id'], job['kind']; tag = f'{mid}_{kind}'
    out = f'{H}/results/{tag}.tsv'; pre = f'{H}/tmp/{tag}'; od = f'{H}/tmp/{tag}_t1k'
    info = {'model_id': mid, 'name': job['name'], 'kind': kind, 'file_gb': job['gb']}; t0 = time.time()
    try:
        os.makedirs(od, exist_ok=True)
        if kind == 'rna' and job['url'].endswith('.bam'):
            r = sh(f'python3 {H}/rna_slice.py "{job["url"]}" {pre}')
            err = None if r.returncode == 0 else 'slice: ' + r.stderr[-300:]
        elif kind == 'rna':                                   # the few RNA files stored as indexed CRAM
            hdr = sh(f'curl -sS --retry 5 -o {pre}.idx "{job["idx"]}" && samtools view -H -X "{job["url"]}" {pre}.idx').stdout
            c = 'chr6' if 'SN:chr6\t' in hdr else '6'
            err = samtools_slice(job, pre, [f'{c}:29500000-33500000'])
        else:
            err = samtools_slice(job, pre, REGIONS)
        if err: raise RuntimeError(err)
        info['pairs'] = sum(1 for _ in open(pre + '_1.fq')) // 4; info['slice_sec'] = round(time.time() - t0)
        ref = f'{H}/hlaidx/hlaidx_{kind}_seq.fa'; xs = ' -s 0.97' if kind == 'dna' else ''
        r = sh(f'{H}/T1K/fastq-extractor -t {THREADS}{xs} -f {ref} -o {od}/cand -1 {pre}_1.fq -2 {pre}_2.fq')
        if not os.path.exists(f'{od}/cand_1.fq'): raise RuntimeError('extract: ' + r.stderr[-300:])
        info['hla_pairs'] = subsample(f'{od}/cand_1.fq', f'{od}/cand_2.fq', MAXPAIRS)
        if info['hla_pairs'] == 0: raise RuntimeError('no HLA reads')
        preset = 'hla' if kind == 'rna' else 'hla-wgs'
        r = sh(f'{H}/T1K/run-t1k -1 {od}/cand_1.fq -2 {od}/cand_2.fq --preset {preset} --noExtraction -f {ref} -t {THREADS} -o x --od {od}')
        if not os.path.exists(f'{od}/x_genotype.tsv'): raise RuntimeError('typing: ' + (r.stderr or r.stdout)[-300:])
        os.replace(f'{od}/x_genotype.tsv', out)
    except Exception as e:
        info['error'] = str(e)[:400]
    finally:
        sh(f'rm -rf {pre}* {od}')
    info['seconds'] = round(time.time() - t0)
    return info


def main():
    jobs = json.load(open(sys.argv[1])); workers = int(sys.argv[2]) if len(sys.argv) > 2 else max(1, (os.cpu_count() or 4) // THREADS)
    os.makedirs(H + '/results', exist_ok=True); os.makedirs(H + '/tmp', exist_ok=True)
    todo = [j for j in jobs if not os.path.exists(f'{H}/results/{j["model_id"]}_{j["kind"]}.tsv')]
    random.Random(3).shuffle(todo)                       # mix RNA and DNA, large and small files
    print(f'{len(jobs)} jobs, {len(jobs) - len(todo)} already done, {workers} workers x {THREADS} threads', flush=True)
    n = 0
    with ProcessPoolExecutor(workers) as ex, open(H + '/results/log.jsonl', 'a') as log:
        for f in as_completed([ex.submit(run, j) for j in todo]):
            info = f.result(); n += 1; log.write(json.dumps(info) + '\n'); log.flush()
            print(f'[{n}/{len(todo)}] {info["name"]} {info["kind"]} {info.get("error") or "ok"} ({info["seconds"]} s)', flush=True)


if __name__ == '__main__':
    main()
