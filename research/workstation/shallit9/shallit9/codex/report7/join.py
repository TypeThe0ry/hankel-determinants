#!/usr/bin/env python3
"""Compare independently verified QD counts with the REPORT6 ledger per order."""
import csv
import sys
from pathlib import Path

p = Path(sys.argv[1])
N = 131072

def require(test, text):
    if not test:
        raise ValueError(text)

with (p/'counts_preflight.tsv').open() as old, (p/'qd_counts.tsv').open() as independent, (p/'comparison.tsv').open('w') as out:
    a = csv.DictReader(old,delimiter='\t')
    b = csv.DictReader(independent,delimiter='\t')
    print('n\tlength\treport6_factors\treport7_factors\tdelta_factors\treport6_candidates\treport7_candidates\tdelta_candidates\treport7_auxiliary\tfirst_pivot_target_zeros',file=out)
    f_total = c_total = aux_total = 0
    orders = 0
    for n,(x,y) in enumerate(zip(a,b,strict=True),1):
        require(int(x['n']) == int(y['n']) == n and int(x['length']) == 2*n-1, f'order mismatch {n}')
        f6,f7,c6 = (int(x[k]) for k in ('report6_factors','report7_factors','report6_candidates'))
        c7,aux,zeros = (int(y[k]) for k in ('candidates','auxiliary','zero_mod'))
        require(f6 == f7 and c6 == c7 and c7 > 0 and f7 > 0 and aux >= 0 and not zeros, f'count/zero mismatch at {n}')
        print(n,2*n-1,f6,f7,f7-f6,c6,c7,c7-c6,aux,zeros,sep='\t',file=out)
        f_total+=f7; c_total+=c7; aux_total+=aux; orders+=1
    require(orders == N, f'only {orders} orders')
    print(f'orders={orders} factor_mismatches=0 candidate_mismatches=0 factors={f_total} candidates={c_total} auxiliary={aux_total}')
