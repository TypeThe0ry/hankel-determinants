#!/usr/bin/env python3
"""Check the REPORT2 integers and reproduce the REPORT4 tables and walls."""
import csv
import gzip
import heapq
import json
from contextlib import ExitStack
from hashlib import sha256
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
OUT = HERE / 'report4'
SIGMA = {1: (1, 2), 2: (2, 3), 3: (1, 4), 4: (3, 2)}
PRIMES = (3, 5, 7)
MODULI = (3, 9, 27, 81)
BATCHES = ((64, 0, 512), (257, 0, 4096), (513, 0, 4096),
           (1025, 0, 512), (1026, 1022, 1026), (2050, 2046, 2050))
NMAX, KMAX = 512, 4096
MISSING = 255


def table(name, header, rows):
    with (OUT / name).open('w', encoding='utf-8', newline='') as f:
        writer = csv.writer(f, delimiter='\t', lineterminator='\n')
        writer.writerow(header)
        writer.writerows(rows)


def expand(word, depth):
    for _ in range(depth):
        word = bytes(c for x in word for c in SIGMA[x])
    return word


def valuation(h, p):
    assert h != 0
    v = 0
    while h % p == 0:
        h //= p
        v += 1
    return v


def exact_small(a):
    """All needed integer cross recurrences, with a shrinking right boundary."""
    rows = [[1] * (len(a) + 2), list(a)]
    for n in range(2, 66):
        prev, older = rows[-1], rows[-2]
        row = []
        for k in range(len(prev) - 2):
            h, remainder = divmod(prev[k] * prev[k + 2] - prev[k + 1] ** 2, older[k + 2])
            assert remainder == 0 and h != 0, (n, k)
            row.append(h)
        rows.append(row)
    assert len(rows[-1]) == KMAX + 1
    return rows


def batch_records(f, nmax, kmin, kmax):
    assert f.readline().split() == [b'n', b'k', b'H', b'v2', b'v3', b'v5', b'v7']
    for n in range(1, nmax + 1):
        for k in range(kmin, kmax + 1):
            rn, rk, tail = f.readline().split(b'\t', 2)
            assert (int(rn), int(rk)) == (n, k), (nmax, kmin, kmax, rn, rk)
            yield n, k, tail
    assert not f.readline(), (nmax, kmin, kmax)


def load_results(small):
    values = np.full((2051, KMAX + 1, 3), MISSING, dtype=np.uint8)
    wall = np.full((NMAX + 1, KMAX + 1), MISSING, dtype=np.uint8)
    wall[0] = 1
    count = duplicates = 0
    previous = None
    previous_tail = None
    with ExitStack() as stack:
        streams = []
        for nmax, kmin, kmax in BATCHES:
            interval = str(kmax) if kmin == 0 else f'{kmin}-{kmax}'
            path = HERE / f'hankel_n{nmax}_k{interval}.tsv.gz'
            f = stack.enter_context(gzip.open(path, 'rb'))
            streams.append(batch_records(f, nmax, kmin, kmax))
        for n, k, tail in heapq.merge(*streams):
            if (n, k) == previous:
                assert tail == previous_tail, (n, k)
                duplicates += 1
                continue
            previous, previous_tail = (n, k), tail
            h, _v2, *recorded = map(int, tail.split())
            assert h != 0
            vp = tuple(valuation(h, p) for p in PRIMES)
            assert vp == tuple(recorded), (n, k, vp, recorded)
            values[n, k] = vp
            count += 1
            if n <= 65:
                assert h == small[n][k], (n, k)
            if n <= NMAX:
                wall[n, k] = h % 81
    assert (count, duplicates) == (2374667, 1354060)
    assert np.all(values[1:514] != MISSING)
    assert np.all(wall < 81)
    print(f'REPORT2 coordinates={count} matching_duplicates={duplicates} '
          f'exact_small_match={65 * (KMAX + 1)}', flush=True)
    return values, wall


def all_start_maxima(a, small, values):
    pairs = {(1, 2)}
    while True:
        words = [SIGMA[x] + SIGMA[y] for x, y in pairs]
        expanded = {pair for word in words for pair in zip(word, word[1:])}
        if expanded <= pairs:
            break
        pairs |= expanded
    assert pairs == {(1, 2), (1, 4), (2, 1), (2, 2), (2, 3), (3, 1), (3, 2), (4, 1), (4, 2)}
    rows = [[0, 1, 1, 0, 0, 0, 0, 0, 0]]
    for n in range(1, 66):
        length = 2 * n - 1
        depth = (length - 1).bit_length()
        block = 1 << depth
        windows = set()
        for pair in pairs:
            word = expand(bytes(pair), depth)
            windows.update(word[r:r + length] for r in range(block))
        representatives = {}
        for k in range(KMAX + 1):
            window = a[k:k + length]
            first = representatives.setdefault(window, k)
            assert small[n][first] == small[n][k]
        assert windows == representatives.keys(), n
        row = [n, block, len(windows)]
        for column, p in enumerate(PRIMES):
            v, k = max((valuation(small[n][k], p), -k) for k in representatives.values())
            measured = values[n, :, column]
            assert (v, -k) == (int(measured.max()), int(measured.argmax()))
            row.extend((v, -k))
        rows.append(row)
    table('maxima_all_k.tsv', ('n', 'B', 'windows', 'max_v3', 'first_k_v3',
                               'max_v5', 'first_k_v5', 'max_v7', 'first_k_v7'), rows)
    print('window_closure n=1..65 verified; pairs=' + ','.join(f'{x}{y}' for x, y in sorted(pairs)),
          flush=True)


def peak_analysis(a, values):
    # 0 is not a positive power. Its distance to the nearest positive power is 1.
    distance = np.array([min(abs(x - (1 << m)) for m in range(14)) for x in range(KMAX + 1)])
    absolute = distance <= 1
    relative = 8 * distance <= np.arange(KMAX + 1)
    geometry, binary, peaks = [], [], []
    for name, area in (('union', values), ('main', values[:514])):
        ns, ks = np.nonzero(area[:, :, 0] != MISSING)
        groups = {
            'absolute_n': absolute[ns], 'absolute_k': absolute[ks],
            'absolute_both': absolute[ns] & absolute[ks],
            'relative_n': relative[ns], 'relative_k': relative[ks],
            'relative_both': relative[ns] & relative[ks],
        }
        aligned = {}
        for m in range(3, 11):
            q = 1 << m
            n_near = (ns + 1) % q <= 2
            k_near = (ks + 1) % q <= 2
            aligned[m] = (n_near, k_near, n_near & k_near)
        baseline = [int(np.count_nonzero(group)) for group in groups.values()]
        baseline_binary = {m: [int(np.count_nonzero(group)) for group in masks]
                           for m, masks in aligned.items()}
        for column, p in enumerate(PRIMES):
            vp = area[ns, ks, column]
            first_window_at = {}
            maximum = int(vp.max())
            for delta in range(3):
                threshold = maximum - delta
                select = vp >= threshold
                count = int(np.count_nonzero(select))
                geometry.append([name, p, threshold, count, len(vp),
                                 *(int(np.count_nonzero(mask[select])) for mask in groups.values()),
                                 *baseline])
                for m, masks in aligned.items():
                    binary.append([name, p, threshold, m, count, len(vp),
                                   *(int(np.count_nonzero(mask[select])) for mask in masks),
                                   *baseline_binary[m]])
                if delta == 0:
                    for n, k in zip(ns[select], ks[select]):
                        window = a[k:k + 2 * n - 1]
                        assert len(window) == 2 * n - 1
                        first_k = first_window_at.setdefault(window, k)
                        peaks.append([name, p, maximum, n, k, format(n, 'b'), format(k, 'b'),
                                      distance[n], distance[k], first_k])
    group_names = tuple(groups)
    table('peak_geometry.tsv', ('scope', 'p', 'threshold', 'high_total', 'sample_total', *group_names,
                                *(f'baseline_{name}' for name in group_names)), geometry)
    table('peak_alignment.tsv', ('scope', 'p', 'threshold', 'm', 'high_total', 'sample_total',
                                 'aligned_n', 'aligned_k', 'aligned_both', 'baseline_n',
                                 'baseline_k', 'baseline_both'), binary)
    table('peak_coordinates.tsv', ('scope', 'p', 'maximum', 'n', 'k', 'n_bin', 'k_bin',
                                   'distance_n', 'distance_k', 'first_peak_k_same_window'), peaks)


def det_mod81(a, n, k):
    """Eliminate modulo 81 with a minimum-valuation pivot in each column."""
    q = 81
    indices = np.arange(n)
    mat = a[k + indices[:, None] + indices[None, :]].astype(np.int32)
    powers = np.array([81 if v == 0 else 3 ** valuation(v, 3) for v in range(q)])
    det = 1
    for i in range(n):
        column_powers = powers[mat[i:, i]]
        p = i + int(column_powers.argmin())
        d = int(powers[mat[p, i]])
        if d == q:
            return 0
        if p != i:
            mat[[p, i], i:] = mat[[i, p], i:]
            det = -det
        pivot = int(mat[i, i])
        det = det * pivot % q
        if det == 0:
            return 0
        tail = mat[i + 1:, i:]
        assert np.all(tail[:, 0] % d == 0)
        factor = (tail[:, 0] // d * pow(pivot // d, -1, q // d)) % (q // d)
        tail[:] = (tail - factor[:, None] * mat[i, i:]) % q
        assert np.all(tail[:, 0] == 0)
    return det


def kernel_counts(wall):
    dyadic = wall[:NMAX, :KMAX]
    cumulative = set()
    for e in range(9):
        q = 1 << e
        full, common, half = set(), set(), set()
        for r in range(q):
            for s in range(q):
                block = dyadic[r::q, s::q]
                full.add(block.tobytes())
                common.add(block[:2, :16].tobytes())
                half.add(block[:2, :8].tobytes())
        cumulative.update(common)
        yield (e, q * q, NMAX // q, KMAX // q, len(full), len(common), len(cumulative), len(half))


def walls_and_kernel(a, wall81, values):
    a = np.frombuffer(a, dtype=np.uint8)
    points = {(n, k) for n in range(9) for k in range(16)}
    points.update(((61, 400), (64, 4096), (127, 0), (128, 1024), (256, 4096), (257, 1357),
                   (384, 1701), (509, 1), (511, 4095), (512, 0), (512, 2048), (512, 4096)))
    for v in range(5):
        n, k = np.argwhere(values[128:513, :, 0] == v)[0]
        points.add((int(n) + 128, int(k)))
    direct = []
    for n, k in sorted(points):
        h = det_mod81(a, n, k)
        assert h == wall81[n, k], (n, k, h, wall81[n, k])
        direct.append((n, k, h))
    table('direct_mod81.tsv', ('n', 'k', 'H_mod81'), direct)
    # The mod-3 reference counts are also checked directly against REPORT1's saved wall.
    reference = (HERE / 'wall_p3_n512_k4096.u8').read_bytes()
    kernel_rows, walls = [], []
    for j, m in enumerate(MODULI, start=1):
        wall = wall81 % m
        data = wall.tobytes()
        if j == 1:
            assert data == reference
        path = OUT / f'wall_mod{m}_n512_k4096.u8'
        path.write_bytes(data)
        assert path.read_bytes() == data
        zeros = data.count(0)
        assert zeros == np.count_nonzero(values[1:513, :, 0] >= j)
        walls.append((j, m, len(data), zeros, sha256(data).hexdigest()))
        for row in kernel_counts(wall):
            kernel_rows.append((j, m, *row))
    expected_mod3 = [(1, 1, 1, 1), (4, 4, 5, 4), (16, 16, 21, 16), (64, 64, 85, 64),
                     (256, 256, 341, 256), (1024, 1024, 1365, 1024), (4096, 4095, 5460, 4092),
                     (16384, 16382, 21842, 16340), (65527, 65527, 87364, 65057)]
    assert [row[-4:] for row in kernel_rows[:9]] == expected_mod3
    table('wall_hashes.tsv', ('j', 'modulus', 'cells', 'zeros', 'sha256'), walls)
    table('kernel_counts.tsv', ('j', 'modulus', 'e', 'candidates', 'full_height', 'full_width',
                                'full_distinct', 'sample_2x16', 'cumulative_2x16', 'sample_2x8'), kernel_rows)
    print(f'wall_mod3 byte_match={len(reference)}; direct_mod81={len(direct)}; '
          'kernel_mod3 matches REPORT1 at all 9 depths', flush=True)


def main():
    OUT.mkdir(exist_ok=True)
    a = expand(b'\x01', (KMAX + 2 * NMAX - 2).bit_length())
    small = exact_small(a[:KMAX + 2 * 65 - 1])
    values, wall81 = load_results(small)
    with (HERE / 'rank1_ab.csv').open(encoding='utf-8', newline='') as f:
        count = 0
        for n, k, h in ((int(r['n']), int(r['k']), int(r['H'])) for r in csv.DictReader(f)):
            assert (n, k) == (1 + count // 301, count % 301)
            assert h == small[n][k]
            count += 1
        assert count == 14448
    print(f'REPORT3 exact_H_match={count}', flush=True)
    all_start_maxima(a, small, values)
    peak_analysis(a, values)
    walls_and_kernel(a, wall81, values)
    print(json.dumps({'numpy': np.__version__, 'status': 'OK'}, sort_keys=True), flush=True)


if __name__ == '__main__':
    main()
