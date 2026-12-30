#!/usr/bin/env python3
"""Generate checked Hankel certificates for distinct windows at orders 25–64."""

import argparse
from pathlib import Path
from textwrap import wrap
from time import perf_counter

from gen_nat_plu_certs import LEAN_ROOT, interval_dispatch, lean_module, prefix
from gen_window_range2 import bound

MODULE = 'ShallitOP9.Cert.WindowRange3'
NS = 'ShallitOP9.WindowRange3'
PRIMES = (65521, 65537, 1000000007)
COVER_SIZE = 256
PROOF_SIZE = 8


def recurrence(samples, p):
    """Berlekamp–Massey, with coefficients in lag order and constant term 1."""
    current, previous = [1], [1]
    degree, shift, previous_inverse = 0, 1, 1
    for i, value in enumerate(samples):
        delta = (value + sum(c * samples[i - j]
                             for j, c in enumerate(current[1:], 1))) % p
        if delta == 0:
            shift += 1
            continue
        saved = current.copy()
        if len(current) < len(previous) + shift:
            current.extend([0] * (len(previous) + shift - len(current)))
        scale = delta * previous_inverse % p
        for j, coefficient in enumerate(previous, shift):
            current[j] = (current[j] - scale * coefficient) % p
        if 2 * degree <= i:
            degree, previous, shift = i + 1 - degree, saved, 1
            previous_inverse = pow(delta, -1, p)
        else:
            shift += 1
    return degree, current


def witnesses(window, n, k):
    # The final moment is zero for the shifted column and one for that column
    # plus the last unit vector. Subtract their solution vectors to get the
    # last-unit-vector witness. Lean checks both matrix-vector identities.
    for p in PRIMES:
        degree, zero = recurrence([*window, 0], p)
        if degree != n:
            continue
        degree, one = recurrence([*window, 1], p)
        if degree != n:
            continue
        zero = ([*zero, *([0] * n)])[1:n + 1][::-1]
        one = ([*one, *([0] * n)])[1:n + 1][::-1]
        last = [(a - b) % p for a, b in zip(zero, one)]
        next_column = [(-c) % p for c in zero]
        return p, last, next_column
    raise ValueError(f'No certificate at order {n}, representative {k}')


def runs_of(reps):
    runs = []
    for j in reps:
        if runs and sum(runs[-1]) == j:
            left, width = runs[-1]
            runs[-1] = left, width + 1
        else:
            runs.append((j, 1))
    return runs


def cert_modules(n, word, representatives, block_size, notice):
    for offset in range(0, len(representatives), block_size):
        mod = f'{MODULE}.N{n:02}C{offset // block_size:02}'
        body = []
        names = []
        stop = min(offset + block_size, len(representatives))
        for first in range(offset, stop, PROOF_SIZE):
            shifts = representatives[first:min(first + PROOF_SIZE, stop)]
            name = f'shifts_{n}_{first}'
            lemma = f'certified_{n}_{first}'
            names.append((name, lemma))
            body += [f'def {name} : List ℕ := {shifts}', '',
                     'set_option maxRecDepth 10000 in', 'set_option maxHeartbeats 0 in',
                     f'theorem {lemma} : ∀ k ∈ {name}, (hankel {n} k).det ≠ 0 :=',
                     f'  certsSound {n - 1} [']
            for k in shifts:
                p, last, next_column = witnesses(word[k:k + 2 * n - 1], n, k)
                comma = ',' if k != shifts[-1] else ''
                body += [f'    ({k}, ⟨{p},', f'      {last},', f'      {next_column}⟩){comma}']
            body += ['  ] (by decide +kernel)', '']
        yield mod, names, lean_module([f'{MODULE}.Check'], NS, body, notice)


def order_module(n, imports, names, reps, representatives, notice):
    shifts = f'reps_{n}'
    mask = f'mask_{n}'
    mask_literal = hex(sum(1 << k for k in representatives))
    shift_lists = ' ++ '.join(name for name, _ in names)
    body = [f'private def {shifts} : List ℕ :=',
            *(f'  {line}' for line in wrap(shift_lists, width=97)), '',
            f'private def {mask} : ℕ :=', f'  {mask_literal}', '',
            'set_option maxRecDepth 10000 in', 'set_option maxHeartbeats 0 in',
            f'private theorem mask_eq_{n} : shiftMask {shifts} = {mask} := by decide +kernel', '',
            'set_option maxRecDepth 10000 in', 'set_option maxHeartbeats 0 in',
            f'private theorem reps_sound_{n} : ∀ j ∈ {shifts}, (hankel {n} j).det ≠ 0 := by',
            f'  simp only [{shifts}, List.forall_mem_append, and_assoc]',
            *(f'  {line}' for line in wrap('exact ⟨' + ', '.join(lemma for _, lemma in names) + '⟩',
                                         width=96, subsequent_indent='  ')), '']
    starts = range(0, len(reps), COVER_SIZE)
    for start in starts:
        stop = min(start + COVER_SIZE, len(reps))
        runs = runs_of(reps[start:stop])
        body += ['set_option maxRecDepth 10000 in', 'set_option maxHeartbeats 0 in',
                 f'private theorem cover_{n}_{start} (k : ℕ) (hlo : {start} ≤ k) (hhi : k < {stop}) :',
                 f'    (hankel {n} k).det ≠ 0 :=',
                 f'  coverDet {n} {start} {stop} {shifts} {mask} [']
        for i in range(0, len(runs), 8):
            body.append('    ' + ', '.join(map(str, runs[i:i + 8])) +
                        (',' if i + 8 < len(runs) else ''))
        body += [f'  ] mask_eq_{n} reps_sound_{n} rfl (by decide +kernel) k hlo hhi', '']
    body += interval_dispatch(f'window_row_{n}', n, 0, len(reps), starts, f'cover_{n}')
    return lean_module([f'{MODULE}.Cover', *imports], NS, body, notice)


def generate(max_n, block_size, counts):
    notice = f'Generated by ../tools/gen_window_range3.py --block-size {block_size}.'
    for n in range(25, max_n + 1):
        m = 2 * n - 1
        hi = bound(m)
        word = bytes(prefix(hi + m - 1))
        first = {}
        reps = [first.setdefault(word[k:k + m], k) for k in range(hi)]
        representatives = list(first.values())
        counts[n] = len(representatives)
        imports, names = [], []
        for mod, new_names, text in cert_modules(n, word, representatives, block_size, notice):
            imports.append(mod)
            names.extend(new_names)
            yield mod, text
        yield f'{MODULE}.N{n:02}', order_module(n, imports, names, reps, representatives, notice)

    window_imports = ['ShallitOP9.Window2']
    window_body = []
    for lo, cap, mod in [(25, 48, MODULE), (49, 64, MODULE + 'High')]:
        if cap > max_n:
            continue
        imports = [f'{MODULE}.N{n:02}' for n in range(lo, cap + 1)]
        body = ['set_option maxHeartbeats 0 in',
                f'theorem range_le{cap} (n k : ℕ) (hn₁ : {lo} ≤ n) (hn₂ : n ≤ {cap})',
                '    (hk : k < windowBound (2 * n - 1)) : (hankel n k).det ≠ 0 := by',
                '  interval_cases n']
        body += [f'  · exact window_row_{n} k (Nat.zero_le _) (lt_of_lt_of_le hk (by decide +kernel))'
                 for n in range(lo, cap + 1)]
        yield mod, lean_module(imports, NS, body, notice)
        window_imports.append(mod)
        window_body += [f'/-- Every Hankel determinant of order at most {cap} is nonzero at every shift. -/',
                        f'theorem hankel_det_ne_zero_all_k_le{cap} (n : ℕ) (hn : n ≤ {cap}) (k : ℕ) :',
                        '    (hankel n k).det ≠ 0 := by',
                        f'  by_cases hsmall : n ≤ {lo - 1}',
                        f'  · exact hankel_det_ne_zero_all_k_le{lo - 1} n hsmall k',
                        '  obtain ⟨j, hj, hwindow⟩ := window_cover (2 * n - 1) (by omega) k',
                        '  rw [hankel_eq_of_window hwindow]',
                        f'  exact WindowRange3.range_le{cap} n j (by omega) hn hj', '']
    yield 'ShallitOP9.Window3', lean_module(window_imports, 'ShallitOP9', window_body, notice)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--max-n', type=int, choices=(48, 64), default=64)
    parser.add_argument('--block-size', type=int, default=32, help='certificates per Lean module')
    parser.add_argument('--output-root', type=Path, default=LEAN_ROOT)
    parser.add_argument('--check', action='store_true', help='compare with the generated sources')
    args = parser.parse_args()
    if args.block_size < 1:
        parser.error('--block-size must be positive')
    start = perf_counter()
    counts = {}
    modules = dict(generate(args.max_n, args.block_size, counts))
    for mod, text in modules.items():
        path = args.output_root.joinpath(*mod.split('.')).with_suffix('.lean')
        if path.is_file() and path.read_text(encoding='utf-8') == text:
            continue
        if args.check:
            parser.exit(1, f'Generated output differs: {path}\n')
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_text(text, encoding='utf-8')
    print(f'{sum(counts.values()):,} certificates in {len(modules):,} modules '
          f'(25–48: {sum(count for n, count in counts.items() if n <= 48):,}), '
          f'{perf_counter() - start:.1f}s')


if __name__ == '__main__':
    main()
