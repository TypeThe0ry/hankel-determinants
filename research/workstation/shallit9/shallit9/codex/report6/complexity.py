"""Finite checks for the exact factor-complexity recurrence in REPORT6."""
import csv
import sys

IMAGE = dict(zip('1234', ('12', '23', '14', '32')))


def expand(word):
    return ''.join(IMAGE[x] for x in word)


def power(word, depth):
    for _ in range(depth):
        word = expand(word)
    return word


def pair_language():
    pairs = set(IMAGE.values())
    while True:
        next_pairs = pairs | {expand(pair)[1:3] for pair in pairs}
        if next_pairs == pairs:
            return pairs
        pairs = next_pairs


def factors(length, parity=None):
    depth = (length - 1).bit_length()
    block = 1 << depth
    words = [power(pair, depth) for pair in pair_language()]
    offsets = range(block) if parity is None else range(parity, block, 2)
    return {word[k:k + length] for word in words for k in offsets}


def main(path):
    pairs = pair_language()
    seed = power('1', 5)
    assert set(seed) == set(IMAGE)
    assert pairs == {seed[i:i + 2] for i in range(len(seed) - 1)}

    even, odd = [factors(4, parity) for parity in (0, 1)]
    assert not even & odd
    five = factors(5)
    assert len({IMAGE[word[0]][1] + word[1:] for word in five}) == len(five)
    assert len({word[:-1] + IMAGE[word[-1]][0] for word in five}) == len(five)
    base = [len(factors(length)) for length in range(1, 10)]
    assert base == [4, 9, 15, 22, 28, 35, 42, 49, 56]
    print(f'parity_fixed_at_length=4 even={len(even)} odd={len(odd)}')
    print(f'endpoint_injectivity_on_length_5={len(five)}/{len(five)} each map')
    print('factor_counts_length_1_to_9=' + ','.join(map(str, base)))

    total_odd = 0
    with open(path, newline='') as file:
        table = csv.reader(file, delimiter='\t')
        assert next(table) == ['length', 'factors']
        for length, (label, count) in enumerate(table, 1):
            count = int(count)
            assert int(label) == length
            assert count == (base[length - 1] if length <= 9 else 7 * (length - 1))
            if length % 2:
                total_odd += count
    print(f'exhaustive_count_table_rows={length} sum_of_odd_length_counts={total_odd}')


if __name__ == '__main__':
    main(sys.argv[1])
