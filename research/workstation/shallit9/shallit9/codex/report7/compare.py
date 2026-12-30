#!/usr/bin/env python3
"""Stream REPORT6's original segment ledger and compare the independent tables."""
import csv
from pathlib import Path
from subprocess import Popen, PIPE
import sys

base = Path(__file__).resolve().parent
old = base.parent / 'report6' / 'n131072'
new = Path(sys.argv[1]).resolve() if len(sys.argv) > 1 else base / 'full'
N = 131072

def require(test, text):
    if not test:
        raise ValueError(text)

def factors(path):
    with path.open() as stream:
        require(stream.readline().rstrip() == 'length\tfactors', str(path))
        out = [0]
        for line in stream:
            length, count = map(int, line.split())
            require(length == len(out) and count > 0, f'factor row: {path} {length}')
            out.append(count)
        require(len(out) == 2*N, f'factor table length: {path}')
        return out

f6, f7 = (factors(p/'factors.tsv') for p in (old, new))
require(f6 == f7, 'a factor count differs')
with (old/'contexts.tsv').open() as ctx:
    blocks = {r['pair']: (int(r['anchor']), int(r['block'])) for r in csv.DictReader(ctx,delimiter='\t')}
covered = {p: [] for p in blocks}
counts = [0]*(N+1)
previous = None
with Popen(['zstd','-qdc',str(old/'wall.tsv.zst')],stdout=PIPE,text=True) as proc:
    require(proc.stdout.readline().rstrip().split('\t') == ['pair','anchor','begin','end','n','first_residue','row_digest_hex','zero_p','zero_both','zero_exact','zero_denom'], 'REPORT6 ledger header')
    for line in proc.stdout:
        pair, anchor, a, b, n, _residue, _digest, *zeros = line.rstrip().split('\t')
        if zeros != ['0','0','0','0']:
            raise ValueError('unexpected old exception')
        n = int(n)
        if n == 1:
            require(previous is None or last == N, 'truncated segment')
            a, b = int(a), int(b)
            require(int(anchor) == blocks[pair][0] and 0 <= a < b <= blocks[pair][1], 'bad segment')
            covered[pair].append((a,b))
            previous = (pair,anchor,str(a),str(b))
            width, last = b-a, 0
        if previous != (pair,anchor,str(a),str(b)) or n != last+1 or n > N:
            raise ValueError('ledger order or segment identity mismatch')
        counts[n] += width
        last = n
    require(proc.wait() == 0 and last == N, 'incomplete ledger')
for p, spans in covered.items():
    end = 0
    for a, b in sorted(spans):
        require(a == end, f'{p}: overlap/gap')
        end = b
    require(end == blocks[p][1], f'{p}: incomplete offsets')

# This intermediate diff reports observation of the independent factor table
# and the read-back of the old ledger even while determinant checking runs.
with (new/'counts_preflight.tsv').open('w') as out:
    out.write('n\tlength\treport6_factors\treport7_factors\treport6_candidates\n')
    for n in range(1,N+1):
        k = 2*n-1
        out.write(f'{n}\t{k}\t{f6[k]}\t{f7[k]}\t{counts[n]}\n')
print(f'factor_length_matches={2*N-1} odd_factor_matches={N} odd_factor_total={sum(f7[1::2])} top_factors={f7[-1]} report6_candidates={sum(counts)}')
