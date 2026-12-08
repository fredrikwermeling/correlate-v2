"""Fetch the reads of one genomic region from a coordinate-sorted BAM that has no index, over HTTP range reads.

  python3 rna_slice.py URL OUT_PREFIX [chrom start end]

Binary search over BGZF blocks for the byte range that holds the region, download only that range, and write
the reads as FASTQ (OUT_1.fq / OUT_2.fq for complete pairs, OUT_s.fq for reads whose mate is outside the region).
"""
import struct, sys, time, urllib.request, zlib, json

MAGIC = b'\x1f\x8b\x08\x04'
COMP = bytes.maketrans(b'ACGTN', b'TGCAN')

def get(url, a, b, tries=5):
    for k in range(tries):
        try:
            return urllib.request.urlopen(urllib.request.Request(url, headers={'Range': f'bytes={a}-{b}'}), timeout=300).read()
        except Exception:
            if k == tries - 1: raise
            time.sleep(2 ** k)

def size(url):
    return int(urllib.request.urlopen(urllib.request.Request(url, method='HEAD'), timeout=60).headers['Content-Length'])

def inflate(raw, i):
    out = bytearray()
    while i + 18 <= len(raw) and raw[i:i + 4] == MAGIC:
        bs = struct.unpack_from('<H', raw, i + 16)[0] + 1
        if i + bs > len(raw): break
        out += zlib.decompress(raw[i:i + bs], 31); i += bs
    return bytes(out), i

def block_start(raw):
    """Offset of the first real BGZF block in raw (the magic can also occur inside compressed data)."""
    i = raw.find(MAGIC)
    while i >= 0:
        try:
            bs = struct.unpack_from('<H', raw, i + 16)[0] + 1
            if raw[i + 12:i + 14] == b'BC' and i + bs <= len(raw):
                zlib.decompress(raw[i:i + bs], 31)
                if i + bs == len(raw) or raw[i + bs:i + bs + 4] == MAGIC: return i
        except Exception: pass
        i = raw.find(MAGIC, i + 1)
    return -1

def aligned(data, off, nref, n=30):
    for _ in range(n):
        if off + 36 > len(data): return False
        bs, ref, pos = struct.unpack_from('<iii', data, off)
        if not (32 < bs < 20000 and -1 <= ref < nref and -1 <= pos < 400_000_000): return False
        off += 4 + bs
    return True

def first_record(data, nref):
    for o in range(min(len(data), 300_000)):
        if aligned(data, o, nref): return o
    return -1

def header(url):
    raw = get(url, 0, 4_000_000); data, _ = inflate(raw, 0)
    assert data[:4] == b'BAM\x01'
    ltext = struct.unpack_from('<i', data, 4)[0]; o = 8 + ltext
    nref = struct.unpack_from('<i', data, o)[0]; o += 4; names = []
    for _ in range(nref):
        ln = struct.unpack_from('<i', data, o)[0]; names.append(data[o + 4:o + 4 + ln - 1].decode()); o += 4 + ln + 4
    return names

def key_at(url, off, nref):
    raw = get(url, off, off + 700_000); i = block_start(raw)
    if i < 0: return None
    data, _ = inflate(raw, i); o = first_record(data, nref)
    if o < 0: return None
    _, ref, pos = struct.unpack_from('<iii', data, o)
    return (ref if ref >= 0 else 10 ** 9, pos)

def find(url, total, nref, target):
    """Largest probed byte offset whose first record sorts before target."""
    lo, hi = 0, total
    while hi - lo > 2 * 1024 * 1024:
        mid = (lo + hi) // 2; k = key_at(url, mid, nref)
        if k is None or k < target: lo = mid
        else: hi = mid
    return lo, hi

def main():
    url, out = sys.argv[1], sys.argv[2]
    chrom, start, end = (sys.argv[3], int(sys.argv[4]), int(sys.argv[5])) if len(sys.argv) > 5 else ('6', 29_500_000, 33_500_000)
    t0 = time.time(); names = header(url); nref = len(names)
    rid = names.index(chrom) if chrom in names else names.index('chr' + chrom)
    total = size(url)
    a, _ = find(url, total, nref, (rid, start)); _, b = find(url, total, nref, (rid, end))
    raw = get(url, a, b + 700_000); i = block_start(raw); data, _ = inflate(raw, i); o = first_record(data, nref)
    reads = {}; n = 0
    while o + 36 <= len(data):
        bs, ref, pos, lname, mapq, bin_, ncig, flag, lseq = struct.unpack_from('<iiiBBHHHi', data, o)
        if o + 4 + bs > len(data): break
        if ref == rid and start <= pos <= end and not flag & 0x900:
            p = o + 36; name = data[p:p + lname - 1]; p += lname + 4 * ncig
            sq = data[p:p + (lseq + 1) // 2]; p += (lseq + 1) // 2; ql = data[p:p + lseq]
            seq = bytes(b'=ACMGRSVTWYHKDBN'[(sq[j >> 1] >> (4 if j % 2 == 0 else 0)) & 15] for j in range(lseq))
            qual = bytes(min(q, 60) + 33 for q in ql) if ql[:1] != b'\xff' else b'I' * lseq
            if flag & 16: seq = seq.translate(COMP)[::-1]; qual = qual[::-1]
            reads.setdefault(name, {})[2 if flag & 128 else 1] = (seq, qual); n += 1
        elif ref > rid or (ref == rid and pos > end): break
        o += 4 + bs
    np_ = 0
    with open(out + '_1.fq', 'wb') as f1, open(out + '_2.fq', 'wb') as f2, open(out + '_s.fq', 'wb') as fs:
        for name, d in reads.items():
            if 1 in d and 2 in d:
                f1.write(b'@' + name + b'/1\n' + d[1][0] + b'\n+\n' + d[1][1] + b'\n'); f2.write(b'@' + name + b'/2\n' + d[2][0] + b'\n+\n' + d[2][1] + b'\n'); np_ += 1
            else:
                for k, (s, q) in d.items(): fs.write(b'@' + name + b'/%d\n' % k + s + b'\n+\n' + q + b'\n')
    print(json.dumps({'chrom': names[rid], 'bytes': b + 700_000 - a, 'file_gb': round(total / 1e9, 1), 'reads': n, 'pairs': np_, 'sec': round(time.time() - t0)}))

if __name__ == '__main__':
    main()
