"""Validate the CSV, cross-check selected determinants, and summarize exact ratios."""
import csv
import json
from collections import Counter
from fractions import Fraction
from math import gcd
from pathlib import Path
import sys
from typing import NamedTuple


CODEX = Path(__file__).resolve().parent
sys.path.insert(0, str(CODEX.parent))
from tools.exact_check import bareiss_det, hankel  # noqa: E402
from tools.seq import MORPHISM, term  # noqa: E402


class Cell(NamedTuple):
    n: int
    k: int
    A: int
    B: int
    H: int
    G: int

    @property
    def coordinate(self):
        return (self.n, self.k)

    @property
    def scale(self):
        return 1 << (self.n - 1)


def valuation(value, prime):
    if value == 0:
        return None
    exponent = 0
    while value % prime == 0:
        value //= prime
        exponent += 1
    return exponent


def extremum_entry(ratios, value):
    return {"value": str(value), "cells": [c.coordinate for q, c in ratios if q == value]}


def largest_finite_valuation(values, prime):
    return max(valuation(value, prime) for value in values if value)


def main():
    with (CODEX / "rank1_ab.csv").open(newline="") as source:
        reader = csv.reader(source)
        assert next(reader) == ["n", "k", "A", "B", "H", "gcd"]
        cells = [Cell(*map(int, fields)) for fields in reader]
    assert [c.coordinate for c in cells] == [(n, k) for n in range(1, 49) for k in range(301)]

    for c in cells:
        assert c.A + 5 * c.B == 2 * c.scale * c.H, c
        assert c.A % c.scale == c.B % c.scale == 0, c
        assert gcd(c.A, c.B) == c.G == c.scale * gcd(2 * c.H, c.B // c.scale), c
        assert (c.A // c.scale - c.B // c.scale) % 2 == 0, c

    ratios = [(Fraction(-c.A, c.B), c) for c in cells if c.A and c.B]
    values = sorted(q for q, _ in ratios)
    frequencies = Counter(values)
    nearest = min(abs(q - 5) for q in values)
    near = [(q, c) for q, c in ratios if abs(q - 5) == nearest]
    bands = [(-5, 0), (0, 1), (1, 2), (2, 4), (4, 5), (5, 6), (6, 10)]
    distribution = {"(-inf,-5)": sum(q < -5 for q in values)}
    for lo, hi in bands:
        distribution[f"[{lo},{hi})"] = sum(lo <= q < hi for q in values)
    distribution["[10,+inf)"] = sum(q >= 10 for q in values)

    with (CODEX / "rank1_ratio_frequency.csv").open("w", newline="") as target:
        writer = csv.writer(target, lineterminator="\n")
        writer.writerow(["numerator", "denominator", "count"])
        for q, count in sorted(frequencies.items()):
            writer.writerow([q.numerator, q.denominator, count])

    # Recompute with the project's Python implementation and the bordered
    # determinant -det([[D,1],[1^T,0]]), independently of second differences.
    # Use the binary automaton for the prefix instead of morphism iteration.
    prefix = [term(i) for i in range(395)]
    assert prefix == list(map(int, (CODEX / "rank1_prefix.txt").read_text().split()))
    selected = {(n, k) for n in range(1, 49) for k in (0, 100, 200, 300)}
    selected.update(c.coordinate for c in cells if 0 in (c.A, c.B, c.H))
    selected.update(c.coordinate for q, c in ratios if q in (values[0], values[-1]))
    selected.update(c.coordinate for _, c in near)
    largest_gcd = max(c.G // c.scale for c in cells)
    selected.update(c.coordinate for c in cells if c.G // c.scale == largest_gcd)
    d = [2 * a - 5 for a in prefix]
    for c in cells:
        if c.coordinate not in selected:
            continue
        D = hankel(d, c.n, c.k)
        border = [row + [1] for row in D] + [[1] * c.n + [0]]
        assert c.A == bareiss_det(D), c
        assert c.B == -bareiss_det(border), c
        assert c.H == bareiss_det(hankel(prefix, c.n, c.k)), c

    block_triples = {}
    for letter in MORPHISM:
        block = [letter]
        for _ in range(5):
            block = [child for parent in block for child in MORPHISM[parent]]
        block_triples[letter] = block[2:5]
    assert block_triples == {1: [2, 3, 2], 2: [1, 4, 1], 3: [2, 3, 2], 4: [2, 3, 2]}
    family_cells = [c for c in cells if c.n == 2 and c.k % 32 == 2]
    assert all(c.A == 0 and c.B in (-4, -12) and c.H == 5 * c.B // 4 for c in family_cells)

    alphas = [c.A // c.scale for c in cells]
    betas = [c.B // c.scale for c in cells]
    primes = {}
    for prime in (2, 3, 5, 7, 11, 13):
        residues = Counter()
        exponents = []
        for q in values:
            if q.denominator % prime:
                residue = q.numerator * pow(q.denominator, -1, prime) % prime
                residues[str(residue)] += 1
            else:
                residues["pole"] += 1
            if q != 5:
                exponents.append(valuation(q.numerator - 5 * q.denominator, prime)
                                 - valuation(q.denominator, prime))
        primes[prime] = {
            "ratio_residues": residues,
            "v_p_ratio_minus_5_range_finite": [min(exponents), max(exponents)],
            "normalized_A_and_B_divisible": sum(a % prime == b % prime == 0 for a, b in zip(alphas, betas)),
            "max_finite_v_p_normalized_A_and_B": [largest_finite_valuation(alphas, prime),
                                                   largest_finite_valuation(betas, prime)],
        }

    gcd_counts = Counter(c.G // c.scale for c in cells)
    gcd_v2 = Counter(valuation(c.G // c.scale, 2) for c in cells if c.G)
    summary = {
        "cells": len(cells),
        "bordered_exact_cross_checks": len(selected),
        "zero_counts_by_n": {
            key: dict(sorted(Counter(c.n for c in cells if getattr(c, key) == 0).items()))
            for key in ("A", "B", "H")
        },
        "n2_k_2_mod_32_triples_by_seed": block_triples,
        "n2_k_2_mod_32_cells_checked": len(family_cells),
        "joint_A_B_zeros": sum(c.A == c.B == 0 for c in cells),
        "finite_nonzero_ratios": len(values),
        "distinct_ratios": len(frequencies),
        "sign_counts": {"positive": sum(q > 0 for q in values), "negative": sum(q < 0 for q in values)},
        "ratio_5_count": frequencies[Fraction(5)],
        "ratio_min": extremum_entry(ratios, values[0]),
        "ratio_max": extremum_entry(ratios, values[-1]),
        "ratio_median": str(values[len(values) // 2]),
        "ratio_bands": distribution,
        "most_frequent_ratios": [(str(q), count) for q, count in frequencies.most_common(10)],
        "min_distance_to_5": str(nearest),
        "nearest_cells": [{"ratio": str(q), "n_k_A_B_H_gcd": list(c)} for q, c in near],
        "gcd_normalized_most_frequent": gcd_counts.most_common(10),
        "gcd_normalized_max": max(gcd_counts),
        "gcd_normalized_max_cells": [list(c) for c in cells if c.G // c.scale == max(gcd_counts)],
        "gcd_normalized_pure_power_of_2": sum(1 for c in cells if c.G and (c.G & (c.G - 1)) == 0),
        "gcd_normalized_zero_count": sum(c.G == 0 for c in cells),
        "gcd_normalized_v2": dict(sorted(gcd_v2.items())),
        "primes": primes,
    }
    print(json.dumps(summary, indent=2))


if __name__ == "__main__":
    main()
