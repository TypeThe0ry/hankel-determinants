"""Enumerate allowed contexts and exact zero rules at 32-aligned blocks."""
from itertools import product

SIGMA = {'1': '12', '2': '23', '3': '14', '4': '32'}


def expand(word, depth):
    for _ in range(depth):
        word = ''.join(SIGMA[x] for x in word)
    return word


def pairs():
    allowed = set(SIGMA.values())
    while True:
        closure = allowed | {SIGMA[a][-1] + SIGMA[b][0] for a, b in allowed}
        if closure == allowed:
            return sorted(allowed)
        allowed = closure


def det_hankel(values, order):
    if order == 0:
        return 1
    matrix = [list(values[i:i + order]) for i in range(order)]
    previous, sign = 1, 1
    for j in range(order - 1):
        pivot_row = next((r for r in range(j, order) if matrix[r][j]), None)
        if pivot_row is None:
            return 0
        if pivot_row != j:
            matrix[pivot_row], matrix[j] = matrix[j], matrix[pivot_row]
            sign = -sign
        pivot = matrix[j][j]
        for i in range(j + 1, order):
            for c in range(j + 1, order):
                matrix[i][c], remainder = divmod(
                    pivot * matrix[i][c] - matrix[i][j] * matrix[j][c], previous
                )
                assert remainder == 0
        previous = pivot
    return sign * matrix[-1][-1]


def zero_rules(max_order):
    # Windows of length 2n-1 start in a 32-block and use at most two blocks.
    assert 2 * max_order - 1 <= 33
    allowed_pairs = pairs()
    blocks = {s: expand(s, 5) for s in (sorted(SIGMA) + allowed_pairs)}
    rules = {}
    for n, r in product(range(1, max_order + 1), range(32)):
        contexts = sorted(SIGMA) if r + (2 * n - 1) <= 32 else allowed_pairs
        zeros = {'A': [], 'B': []}
        for context in contexts:
            a = tuple(map(int, blocks[context][r:r + 2 * n - 1]))
            assert len(a) == 2 * n - 1
            d = tuple(2 * x - 5 for x in a)
            delta = tuple(a[i + 2] - 2 * a[i + 1] + a[i] for i in range(len(a) - 2))
            if det_hankel(d, n) == 0:
                zeros['A'].append(context)
            if det_hankel(delta, n - 1) == 0:
                zeros['B'].append(context)
        for symbol, matches in zeros.items():
            if matches:
                rules[symbol, n, r] = (len(contexts[0]), tuple(matches), matches == contexts)
    return rules


def representative_starts():
    # A 191-term factor of a is contained in sigma^8 of a legal pair.
    width = 191
    allowed = set()
    for pair in pairs():
        word = expand(pair, 8)
        allowed.update(word[r:r + width] for r in range(256))
    prefix = expand('1', 13)
    first = {}
    for k in range(len(prefix) - width + 1):
        first.setdefault(prefix[k:k + width], k)
    assert set(first) == allowed
    return sorted(first.values())
