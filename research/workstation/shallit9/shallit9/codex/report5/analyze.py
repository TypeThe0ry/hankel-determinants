"""Check REPORT3 overlap and classify exact zeros and p-adic valuations."""
import csv
import json
import math
from collections import Counter
from pathlib import Path

from blocks import expand, zero_rules

HERE = Path(__file__).resolve().parent
PRIMES = (2, 3, 5, 7)


def cells(path):
    with path.open() as stream:
        for row in csv.DictReader(stream):
            yield tuple(int(row[key]) for key in ('n', 'k', 'A', 'B', 'H'))


def valuation(value, p):
    if value == 0:
        return math.inf
    value = abs(value)
    if p == 2:
        return (value & -value).bit_length() - 1
    exponent = 0
    while value % p == 0:
        exponent += 1
        value //= p
    return exponent


def printable(value):
    return 'inf' if value == math.inf else value


def main():
    old = {(n, k): (A, B, H) for n, k, A, B, H in cells(HERE.parent / 'rank1_ab.csv')}
    assert len(old) == 48 * 301
    rules = zero_rules(17)
    letters = expand('1', 7)
    valuations = {p: {
        'compare_A_to_5B': Counter(), 'excess': Counter(), 'tie_excess': Counter(),
        'compare_A_to_B': Counter(), 'excess_vs_raw_min': Counter(), 'first_carry': None,
        'max_carry_examples': [], 'v_R': Counter(), 'v_R_minus_5': Counter(),
    } for p in PRIMES}
    count = {key: Counter() for key in ('report3', 'expanded')}
    by_order = {key: {symbol: Counter() for symbol in 'AB'} for key in count}
    overlap = 0
    with (HERE / 'zero_rules.csv').open('w') as rf, (HERE / 'zeros.csv').open('w') as zf, \
            (HERE / 'remaining_zeros.csv').open('w') as uf:
        rule_file, zero_file, remaining_file = (csv.writer(f, lineterminator='\n') for f in (rf, zf, uf))
        rule_file.writerow(('symbol', 'n', 'r', 'context_length', 'legal_zero_contexts', 'all_contexts'))
        for (symbol, n, r), (width, options, unconditional) in sorted(rules.items()):
            rule_file.writerow((symbol, n, r, width, ' '.join(options), int(unconditional)))
        header = ('symbol', 'n', 'k', 'in_report3', 'classification', 'r', 'context')
        zero_file.writerow(header)
        remaining_file.writerow(header)
        for n, k, A, B, H in cells(HERE / 'ab.csv'):
            assert 1 <= n <= 96 and 0 <= k <= 1024 and H and (A or B)
            in_old = n <= 48 and k <= 300
            if in_old:
                assert old[n, k] == (A, B, H)
                overlap += 1
            m, r = divmod(k, 32)
            for symbol, value in (('A', A), ('B', B)):
                rule = rules.get((symbol, n, r))
                context = '' if rule is None else letters[m:m + rule[0]]
                predicted = bool(rule and context in rule[1])
                assert predicted == (value == 0), (symbol, n, k)
                if not value:
                    classification = ('all_contexts' if rule[2] else
                                      'one_block' if rule[0] == 1 else 'cross_block')
                    row = (symbol, n, k, int(in_old), classification, r, context)
                    zero_file.writerow(row)
                    if not rule[2]:
                        remaining_file.writerow(row)
                    for region in (('expanded', 'report3') if in_old else ('expanded',)):
                        count[region][f'{symbol}_{classification}'] += 1
                        by_order[region][symbol][n] += 1
            for p, stat in valuations.items():
                va, vb = valuation(A, p), valuation(B, p)
                weighted = vb + (p == 5)
                vs = valuation(H, p) + (n if p == 2 else 0)
                excess = vs - min(va, weighted)
                assert excess >= 0 and (va == weighted or excess == 0)
                relation = 'equal' if va == weighted else 'less' if va < weighted else 'greater'
                raw_relation = 'equal' if va == vb else 'less' if va < vb else 'greater'
                stat['compare_A_to_5B'][relation] += 1
                stat['compare_A_to_B'][raw_relation] += 1
                stat['excess'][excess] += 1
                stat['excess_vs_raw_min'][vs - min(va, vb)] += 1
                if va == weighted:
                    stat['tie_excess'][excess] += 1
                if excess:
                    example = dict(n=n, k=k, A=A, B=B, H=H, v_A=printable(va),
                                   v_B=printable(vb), v_sum=vs, excess=excess)
                    if stat['first_carry'] is None:
                        stat['first_carry'] = example
                    maximum = stat['max_carry_examples']
                    if not maximum or excess > maximum[0]['excess']:
                        stat['max_carry_examples'] = [example]
                    elif excess == maximum[0]['excess']:
                        maximum.append(example)
                if B:
                    stat['v_R'][printable(va - vb)] += 1
                    stat['v_R_minus_5'][vs - vb] += 1
    assert overlap == len(old)
    for stat in valuations.values():
        stat['v_R'] = {str(key): count for key, count in stat['v_R'].items()}
    print(json.dumps(dict(report3_overlap=overlap, zero_counts=count, zero_orders=by_order,
                          valuations=valuations), indent=2, sort_keys=True))


if __name__ == '__main__':
    main()
