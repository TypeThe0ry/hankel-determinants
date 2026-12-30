"""Certify all k at orders <=96 using the finite factor set of the fixed point."""
import csv
import math
import sys
from collections import Counter
from pathlib import Path

from blocks import expand, pairs, representative_starts, zero_rules

HERE = Path(__file__).resolve().parent
PRIME = 999983
SMALL = (3, 5, 7, 11, 13, 17, 19)
ORDER = 96


def modular_wall(word):
    rows = [[1] * (len(word) + 2), list(map(int, word))]
    for n in range(2, ORDER + 1):
        previous = rows[n - 1]
        older = rows[n - 2]
        row = []
        for r in range(len(previous) - 2):
            assert older[r + 2], (n - 2, r + 2)
            numerator = previous[r] * previous[r + 2] - previous[r + 1] ** 2
            row.append(numerator * pow(older[r + 2], -1, PRIME) % PRIME)
        assert all(row), (n, row.index(0))
        rows.append(row)
    return rows


def main():
    assert all(PRIME % d for d in range(2, math.isqrt(PRIME) + 1))
    reps = set(representative_starts())
    prefix = expand('1', 13)
    residues = {}
    for pair in pairs():
        word = expand(pair, 8)
        wall = modular_wall(word)
        for r in range(256):
            factor = word[r:r + 2 * ORDER - 1]
            column = tuple(wall[n][r] for n in range(1, ORDER + 1))
            assert residues.setdefault(factor, column) == column
    assert {prefix[k:k + 2 * ORDER - 1] for k in reps} == set(residues)
    witnesses, examples, raw_divisible = Counter(), {}, {}
    sample_witnesses = Counter()
    rules = zero_rules(17)
    exact_matches = 0
    high_order_zeros = Counter()
    with (HERE / 'ab.csv').open() as rectangle, (HERE / 'certificates.csv').open('w') as dest:
        rectangle_rows = csv.DictReader(rectangle)
        writer = csv.writer(dest, lineterminator='\n')
        writer.writerow(('n', 'k_representative', 'smallest_odd_witness', 'H_mod_witness', 'H_mod_999983'))
        for index, row in enumerate(csv.DictReader(sys.stdin)):
            k, n = int(row['k']), int(row['n'])
            assert (k, n - 1) == divmod(index, ORDER), (n, k)
            if k not in reps and k > 1024:
                continue
            H = int(row['H'])
            q = next(q for q in SMALL if H % q)
            if k <= 1024:
                assert row == next(rectangle_rows)
                sample_witnesses[q] += 1
            if k not in reps:
                continue
            res = residues[prefix[k:k + 2 * ORDER - 1]][n - 1]
            assert H % PRIME == res and res != 0
            m, r = divmod(k, 32)
            for symbol in 'AB':
                rule = rules.get((symbol, n, r))
                actual_zero = int(row[symbol]) == 0
                if n > 17 and actual_zero:
                    high_order_zeros[symbol] += 1
                assert actual_zero == bool(rule and prefix[m:m + rule[0]] in rule[1])
            exact_matches += 1
            witnesses[q] += 1
            examples.setdefault(q, (n, k))
            for p in SMALL:
                if H % p == 0:
                    raw_divisible.setdefault(p, (n, k))
            writer.writerow((n, k, q, H % q, res))
    assert index + 1 == ORDER * (max(reps) + 1)
    assert exact_matches == ORDER * len(reps) and not high_order_zeros
    assert sum(sample_witnesses.values()) == ORDER * 1025
    print('legal pairs:', ' '.join(pairs()))
    print('distinct factors:', len(reps), 'length:', 2 * ORDER - 1, 'max representative k:', max(reps))
    print('orders:', ORDER, 'modular prime:', PRIME, 'exact matches:', exact_matches)
    print('zeros above n=17:', dict(high_order_zeros))
    print('least odd witness, rectangle:', dict(sorted(sample_witnesses.items())))
    print('least odd witness, all representatives:', dict(sorted(witnesses.items())))
    print('least odd witness examples:', dict(sorted(examples.items())))
    print('each small prime divides H at an example:', dict(sorted(raw_divisible.items())))


if __name__ == '__main__':
    main()
