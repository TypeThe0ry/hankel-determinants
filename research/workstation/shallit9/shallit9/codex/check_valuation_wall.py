#!/usr/bin/env python3
"""Cross-check overlapping rectangles, direct Bareiss, and the dyadic identities."""
from collections import Counter
import gzip
import heapq
from pathlib import Path
import sys

from analyze_valuations import MORPH, prefix

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT/'tools'))
from exact_check import bareiss_det, hankel  # noqa: E402

TAGS = ('n64_k512', 'n257_k4096', 'n513_k4096', 'n1025_k512',
        'n1026_k1022-1026', 'n2050_k2046-2050')
BAREISS_ORDERS = (1, 2, 3, 5, 7, 10, 13, 17, 27, 33, 56, 59, 64, 65)
BAREISS_OFFSETS = (0, 5, 23, 53, 64, 110, 184, 479, 512, 4096)


def rows(tag):
    with gzip.open(ROOT/'codex'/f'hankel_{tag}.tsv.gz', 'rb') as stream:
        assert next(stream) == b'n\tk\tH\tv2\tv3\tv5\tv7\n'
        for line in stream:
            n, k, payload = line.split(b'\t', 2)
            yield (int(n), int(k)), payload


def main():
    seen = {}
    asks = {(n, k) for n in BAREISS_ORDERS for k in BAREISS_OFFSETS}
    for m in range(1, 12):
        M = 2**m
        asks.update(((M, M), (M, M+1), (M+1, M-1), (M+1, M)))
    overlap = unique = 0
    last_key, last_payload = None, None
    for key, payload in heapq.merge(*(rows(tag) for tag in TAGS), key=lambda row: row[0]):
        if key == last_key:
            assert payload == last_payload, key
            overlap += 1
            continue
        if key in asks:
            seen[key] = tuple(map(int, payload.split()))
        unique += 1
        last_key, last_payload = key, payload
    assert unique == 2374667 and asks == seen.keys()
    print(f'Unique cells={unique}; matching repeated entries={overlap}')
    a = list(map(int, prefix(4096+2*max(BAREISS_ORDERS))))
    for n in BAREISS_ORDERS:
        for k in BAREISS_OFFSETS:
            assert bareiss_det(hankel(a, n, k)) == seen[n, k][0], (n, k)
    print(f'Read-only tools/exact_check.py Bareiss checks={len(BAREISS_ORDERS)*len(BAREISS_OFFSETS)}')
    for seed in MORPH:
        word = seed
        for _ in range(4):
            word = ''.join(MORPH[c] for c in word)
        counts = Counter(word)
        assert all(not (counts[c] % 2) for c in MORPH)
        print(f'sigma^4({seed})={word}; counts(1,2,3,4)={tuple(counts[c] for c in MORPH)}')
    a = prefix(3*2**11+1)
    print('m\tM\tv2(M,M)\tv2(M+1,M-1)\tv2(M+1,M)\tv3(M,M)\tv5(M,M)\tv7(M,M)')
    for m in range(1, 12):
        M = 2**m
        diagonal, v2, v3, v5, v7 = seen[M, M]
        assert seen[M, M+1][0] == -diagonal
        assert seen[M+1, M][0] == -diagonal
        delta = int(a[M-1])-int(a[2*M-1])
        assert delta == (2 if m % 3 == 0 else -1)
        assert seen[M+1, M-1][0] == -delta*diagonal
        if m >= 4:
            assert v2 >= M//16
        print(m, M, v2, seen[M+1, M-1][1], seen[M+1, M][1], v3, v5, v7, sep='\t')


if __name__ == '__main__':
    main()
