#!/usr/bin/env python3
"""Summarize certified signed Hankel determinants and check their valuations."""
import argparse
from collections import Counter, defaultdict
from functools import lru_cache
import gzip
import json
import math
from pathlib import Path
import subprocess

PRIMES = (2, 3, 5, 7)
SMALL = tuple(p for p in range(5, 98) if all(p % d for d in range(2, math.isqrt(p)+1)))
FACTOR_LIMIT = 10**12
ROOT = Path(__file__).resolve().parent.parent
MORPH = {"1": "12", "2": "23", "3": "14", "4": "32"}
BOUNDS = {3: [(2, 1), (3, 2)], 5: [(1, 1), (9, 10)], 7: [(1, 1), (4, 5)]}


def cells(path, nmax, kmin, kmax):
    with gzip.open(path, 'rt', encoding='ascii') as stream:
        assert next(stream) == 'n\tk\tH\tv2\tv3\tv5\tv7\n'
        for index, line in enumerate(stream):
            n, k, h, *values = map(int, line.split())
            assert n == 1+index//(kmax-kmin+1) and k == kmin+index%(kmax-kmin+1)
            assert h != 0 and len(values) == 4
            yield n, k, h, tuple(values)
        assert index+1 == nmax*(kmax-kmin+1)


def check_valuations(h, values):
    magnitude = abs(h)
    v2 = (magnitude & -magnitude).bit_length()-1
    assert v2 == values[0]
    for prime, value in zip(PRIMES[1:], values[1:]):
        quotient, remainder = divmod(magnitude, prime**value)
        assert remainder == 0 and quotient % prime != 0
    return magnitude // ((3**values[1]) << v2)


def prefix(length):
    word = '1'
    while len(word) < length:
        word = ''.join(MORPH[c] for c in word)
    return word


def global_window_coverage(nmax, kmax):
    """Compute which initial rows include every window occurring at any shift."""
    pairs = {'12'}
    while True:
        expanded = pairs | {MORPH[letter] for pair in pairs for letter in pair}
        expanded |= {MORPH[a][-1]+MORPH[b][0] for a, b in pairs}
        if expanded == pairs:
            break
        pairs = expanded
    word = prefix(kmax + 2*nmax)
    rows = []
    for n in range(1, nmax+1):
        length = 2*n-1
        block = 1 << (length-1).bit_length()
        seen = {word[k:k+length] for k in range(kmax+1)}
        level = {c: c for c in MORPH}
        for _ in range(block.bit_length()-1):
            level = {c: level[MORPH[c][0]]+level[MORPH[c][1]] for c in MORPH}
        all_windows = set()
        for a, b in sorted(pairs):
            repeated = level[a]+level[b]
            all_windows.update(repeated[k:k+length] for k in range(block))
        assert seen <= all_windows
        if seen == all_windows:
            rows.append(n)
    return {'pairs': sorted(pairs), 'complete_rows': rows}


@lru_cache(maxsize=1)
def trial_primes():
    limit = math.isqrt(FACTOR_LIMIT)
    sieve = bytearray(b'\x01')*(limit+1)
    sieve[0:2] = b'\x00\x00'
    for p in range(2, math.isqrt(limit)+1):
        if sieve[p]:
            count = 1+(limit-p*p)//p
            sieve[p*p::p] = bytes(count)
    return tuple(i for i, is_prime in enumerate(sieve) if is_prime)


@lru_cache(maxsize=None)
def prime_under_limit(p):
    assert p <= FACTOR_LIMIT
    if p < 2:
        return False
    root = math.isqrt(p)
    for divisor in trial_primes():
        if divisor > root:
            return True
        if p % divisor == 0:
            return False
    return True


def factor_complete(weight):
    spectrum = Counter()
    multiplicity = Counter()
    inputs = sorted(weight)
    for start in range(0, len(inputs), 1024):
        group = inputs[start:start+1024]
        result = subprocess.run(['factor'], input='\n'.join(map(str, group))+'\n',
                                text=True, capture_output=True, check=True)
        assert len(result.stdout.splitlines()) == len(group)
        for line, value in zip(result.stdout.splitlines(), group, strict=True):
            head, raw = line.split(':')
            factors = list(map(int, raw.split()))
            assert int(head) == value == math.prod(factors)
            for prime, exp in Counter(factors).items():
                assert prime > SMALL[-1] and prime_under_limit(prime)
                spectrum[prime] += weight[value]
                multiplicity[prime] += weight[value]*exp
    return spectrum, multiplicity


def summarize(path, nmax, kmin, kmax, factor=False, main=False):
    peaks = [[[-1, None, 0] for _ in PRIMES] for _ in range(nmax+1)]
    maxima = [[-1, None, None, 0] for _ in PRIMES]
    ratios = [[-1, None, None, None] for _ in PRIMES]
    bound_failures = {(p, u, w): [0, None] for p, bounds in BOUNDS.items() for u, w in bounds}
    linear_violations = [0, None]
    linear_excess = [-math.inf, None, None, None]
    small_residual_factors = Counter()
    small_residual_multiplicity = Counter()
    fully_factored_small_factors = Counter()
    cofactor_weight = Counter()
    smooth = Counter()
    units = defaultdict(Counter)
    unit_first = {}
    closest_nonunit = [None, None, None, None]
    near_n = defaultdict(Counter)
    near_k = defaultdict(Counter)
    witnesses = {}
    small_walls = {}
    cutoff_train = (64, 512)
    if main:
        for p in PRIMES:
            raw = (ROOT/'codex'/f'wall_p{p}_n512_k4096.u8').read_bytes()
            assert len(raw) == 513*4097
            small_walls[p] = raw
    segments = {'base': [[-1, None, None, None] for _ in PRIMES],
                'extension': [[-1, None, None, None] for _ in PRIMES]}
    for n, k, h, values in cells(path, nmax, kmin, kmax):
        residual = check_valuations(h, values)
        if main and n <= 512:
            for p, raw in small_walls.items():
                assert raw[4097*n+k] == h % p
        if residual == 1:
            smooth[n] += 1
        if abs(h) == 1:
            units[n][h] += 1
            unit_first.setdefault((n, h), k)
        if n >= 8 and (closest_nonunit[0] is None or abs(h) < closest_nonunit[0]):
            closest_nonunit = [abs(h), n, k, h]
        log_arg = n+k
        lg = math.log2(log_arg) if log_arg > 1 else 0
        segment = 'base' if n <= cutoff_train[0] and k <= cutoff_train[1] else 'extension'
        for j, (p, value) in enumerate(zip(PRIMES, values)):
            peak = peaks[n][j]
            if value > peak[0]:
                peaks[n][j] = [value, k, 1]
            elif value == peak[0]:
                peak[2] += 1
            if value > maxima[j][0]:
                maxima[j] = [value, n, k, 1]
            elif value == maxima[j][0]:
                maxima[j][3] += 1
            ratio = value/lg if lg else 0
            for dest in (ratios, segments[segment]):
                if ratio > dest[j][0]:
                    dest[j] = [ratio, n, k, value]
            for num, den in BOUNDS.get(p, []):
                if 1 << (value*den) > log_arg**num:
                    failure = bound_failures[p, num, den]
                    failure[0] += 1
                    if failure[1] is None:
                        failure[1] = [n, k, value]
        excess = (values[0]-n/2)/lg if lg else 0
        if excess > linear_excess[0]:
            linear_excess = [excess, n, k, values[0]]
        if 2*values[0] > n and 1 << (2*values[0]-n) > log_arg**4:
            linear_violations[0] += 1
            if linear_violations[1] is None:
                linear_violations[1] = [n, k, values[0]]
        power = 1 << (n.bit_length()-1)
        if n-power > 2*power-n:
            power *= 2
        if power >= 16 and abs(n-power) <= power//4:
            near = abs(n-power) <= 1
            high = values[0] >= power//4
            near_n[power][f'near={near},high={high}'] += 1
            if near:
                aligned = (k % power) in (0, 1, power-1)
                near_k[power][f'aligned={aligned},high={high}'] += 1
        for m in (power//2, power, 2*power):
            if m >= 2 and m-2 <= n <= m+2 and m-2 <= k <= m+2:
                witnesses[n, k] = [h, *values]
        if factor:
            known = []
            for p in SMALL:
                if residual % p == 0:
                    exp = 0
                    while residual % p == 0:
                        residual //= p
                        exp += 1
                    small_residual_factors[p] += 1
                    small_residual_multiplicity[p] += exp
                    known.append(p)
            if residual <= FACTOR_LIMIT:
                cofactor_weight[residual] += 1
                fully_factored_small_factors.update(known)
    results = dict(nmax=nmax, kmin=kmin, kmax=kmax, maxima=maxima, ratios=ratios,
                   ratios_by_segment=segments, units={n: dict(c) for n, c in units.items()},
                   unit_first={f'{n},{sign}': k for (n, sign), k in unit_first.items()},
                   smooth_23=dict(smooth), min_magnitude_n_ge_8=closest_nonunit,
                   bound_failures={f'{p},{u},{w}': a for (p, u, w), a in bound_failures.items()},
                   linear_violations=linear_violations, linear_excess=linear_excess,
                   dyadic_points={f'{n},{k}': vec for (n, k), vec in sorted(witnesses.items())},
                   near_n={m: dict(c) for m, c in near_n.items()}, near_k={m: dict(c) for m, c in near_k.items()})
    if main:
        results['small_wall_comparisons'] = len(small_walls)*512*4097
        results['global_window_coverage'] = global_window_coverage(nmax, kmax)
    if factor:
        larger, multiplicity = factor_complete(cofactor_weight)
        results.update(small_factor_cells=dict(small_residual_factors),
                       small_factor_multiplicity=dict(small_residual_multiplicity),
                       completely_factored_cells=cofactor_weight.total(),
                       small_prime_smooth_cells=cofactor_weight[1],
                       cofactor_limit=FACTOR_LIMIT,
                       full_factor_frequency=dict(fully_factored_small_factors+larger),
                       larger_factor_multiplicity=dict(multiplicity))
    return results, peaks


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('nmax', type=int)
    parser.add_argument('kmax', type=int)
    parser.add_argument('--kmin', type=int, default=0)
    parser.add_argument('--main', action='store_true')
    parser.add_argument('--factor', action='store_true')
    args = parser.parse_args()
    k = str(args.kmax) if not args.kmin else f'{args.kmin}-{args.kmax}'
    tag = f'n{args.nmax}_k{k}'
    directory = ROOT/'codex'
    if args.main and (args.nmax, args.kmin, args.kmax) != (513, 0, 4096):
        parser.error('--main requires the main n513_k4096 rectangle')
    results, peaks = summarize(directory/f'hankel_{tag}.tsv.gz', args.nmax, args.kmin, args.kmax,
                               factor=args.factor, main=args.main)
    (directory/f'stats_{tag}.json').write_text(json.dumps(results, indent=2, sort_keys=True)+'\n')
    with (directory/f'peaks_{tag}.tsv').open('w', encoding='ascii') as stream:
        print('n\t'+'\t'.join(f'v{p}\tk{p}\tcount{p}' for p in PRIMES), file=stream)
        for n in range(1, len(peaks)):
            print(n, *(value for record in peaks[n] for value in record), sep='\t', file=stream)
    print(tag, 'maxima', results['maxima'], 'ratios', results['ratios'])


if __name__ == '__main__':
    main()
