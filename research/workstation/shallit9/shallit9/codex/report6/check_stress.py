"""Check the forced small-prime fallbacks against rational Gaussian elimination."""
import csv
from fractions import Fraction
from pathlib import Path
import sys

from complexity import power


def exact_det(word, offset, n):
    matrix = [[Fraction(int(word[offset + i + j])) for j in range(n)] for i in range(n)]
    result = Fraction(1)
    for j in range(n):
        k = next((k for k in range(j, n) if matrix[k][j]), n)
        if k == n:
            return 0
        if k != j:
            matrix[j], matrix[k] = matrix[k], matrix[j]
            result = -result
        pivot = matrix[j][j]
        result *= pivot
        for row in matrix[j + 1:]:
            scale = row[j] / pivot
            for i in range(j + 1, n):
                row[i] -= scale * matrix[j][i]
    assert result.denominator == 1
    return result.numerator


def main(path):
    base = Path(path)
    with (base / 'wall.tsv').open() as source:
        rows = list(csv.DictReader(source, delimiter='\t'))
    with (base / 'exceptions.tsv').open() as source:
        exceptions = {(row['pair'], int(row['offset']), int(row['n'])):
                      (int(row['residue_q']), row['exact_H']) for row in csv.DictReader(source, delimiter='\t')}
    total = exact_checks = 0
    for row in rows:
        pair = row['pair']
        n, begin, end, first, z1, z2, z3, _ = (int(row[key]) for key in (
            'n', 'begin', 'end', 'first_residue', 'zero_p', 'zero_both', 'zero_exact', 'zero_denom'))
        word = power(pair, 4)
        digest, p_zero, both_zero, exact_zero = 0xcbf29ce484222325, 0, 0, 0
        for offset in range(begin, end):
            h = exact_det(word, offset, n)
            if offset == begin:
                assert h % 2 == first
            digest = ((digest ^ (h % 2)) * 0x100000001b3) & ((1 << 64) - 1)
            if not h % 2:
                p_zero += 1
                residue, raw = exceptions.pop((pair, offset, n))
                assert residue == h % 3
                if residue:
                    assert raw == '-'
                else:
                    both_zero += 1
                    exact_zero += h == 0
                    assert int(raw) == h
                    exact_checks += 1
            total += 1
        assert (digest, p_zero, both_zero, exact_zero) == (int(row['row_digest_hex'], 16), z1, z2, z3)
    assert not exceptions and total == 1152 and exact_checks == 94
    print(f'rational_gaussian_cells={total} exact_fallback_matches={exact_checks}')


if __name__ == '__main__':
    main(sys.argv[1])
