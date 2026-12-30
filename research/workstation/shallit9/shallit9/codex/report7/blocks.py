#!/usr/bin/env python3
"""Exact finite tests for the dyadic block decomposition and reductions."""
from collections import defaultdict
from fractions import Fraction as Q
from functools import cache
import json

sigma = {1:(1,2), 2:(2,3), 3:(1,4), 4:(3,2)}

def morph(w):
    return tuple(d for c in w for d in sigma[c])

word = (1,)
for _ in range(12):
    word = morph(word)

def determinant(mat):
    """Rational Gaussian elimination, distinct from Task A's fallback."""
    b = [list(map(Q, row)) for row in mat]
    d = Q(1)
    for j in range(len(b)):
        i = next((i for i in range(j, len(b)) if b[i][j]), None)
        if i is None:
            return Q(0)
        if i != j:
            b[i], b[j] = b[j], b[i]
            d = -d
        d *= b[j][j]
        for i in range(j+1,len(b)):
            c = b[i][j]/b[j][j]
            if c:
                for k in range(j+1,len(b)):
                    b[i][k] -= c*b[j][k]
    return d

def hankel(n,k):
    return [list(word[k+i:k+i+n]) for i in range(n)]

@cache
def H(n,k):
    d = determinant(hankel(n,k))
    assert d.denominator == 1
    return d.numerator

def solve(a,b):
    """Solve AX=B exactly by Gauss-Jordan on an augmented matrix."""
    n = len(a)
    m = [list(map(Q, a[i]+b[i])) for i in range(n)]
    for j in range(n):
        i = next((i for i in range(j,n) if m[i][j]),None)
        if i is None:
            return None
        m[i],m[j] = m[j],m[i]
        d = m[j][j]
        m[j] = [x/d for x in m[j]]
        for i in range(n):
            if i != j:
                e = m[i][j]
                m[i] = [x-e*y for x,y in zip(m[i],m[j])]
    return [r[n:] for r in m]

def transpose(m):
    return [list(r) for r in zip(*m)]

def schur(a,b,d):
    x = solve(a,b)
    if x is None:
        return None
    bt = transpose(b)
    return [[v-sum(u*z for u,z in zip(bt[i], col))
             for v,col in zip(row,zip(*x))] for i,row in enumerate(d)]

def nonhankel(m):
    return any(m[i+1][j] != m[i][j+1] for i in range(len(m)-1) for j in range(len(m)-1))

blocks_checked = defaultdict(int)
for m in range(1,5):
    images = {c:(c,) for c in sigma}
    for _ in range(m):
        images = {c:morph(v) for c,v in images.items()}
    q = 1 << m
    for n in range(1,9):
        grp = [i for r in range(q) for i in range(r,n,q)]
        for k in range(64):
            for start in range(q):
                permuted = [[word[q*k+start+i+j] for j in grp] for i in grp]
                model = []
                for i in grp:
                    row = []
                    for j in grp:
                        carry,projection = divmod(start+i%q+j%q,q)
                        anchor = k+i//q+j//q+carry
                        row.append(images[word[anchor]][projection])
                    model.append(row)
                assert permuted == model, (m,n,k,start)
                blocks_checked[m] += 1

pairs = defaultdict(dict)
product_matches = defaultdict(int)
product_reject = {}
collision = {}
category_counter = defaultdict(int)
first = {}
for n in range(1,9):
    for k in range(128):
        h = (H(n,k),H(n,k+1))
        for r in range(2):
            for N in (2*n-1,2*n):
                d0 = H(N,2*k+r)
                key = (N,r)
                old = pairs[key].setdefault(h,(k,d0))
                if old[1] != d0:
                    collision.setdefault(f'N={N},r={r}',dict(n=n,N=N,r=r,smaller=list(h),k1=old[0],k2=k,H1=old[1],H2=d0))
                if N==2*n:
                    product = h[0]*h[1]
                    if product==d0:
                        product_matches[r] += 1
                    else:
                        product_reject.setdefault(r,dict(n=n,k=k,H=d0,product=product))
                if N==1:
                    continue
                even,odd=list(range(0,N,2)),list(range(1,N,2))
                hk=hankel(N,2*k+r)
                a=[[hk[i][j] for j in even] for i in even]
                b=[[hk[i][j] for j in odd] for i in even]
                d=[[hk[i][j] for j in odd] for i in odd]
                swapped = {'A':(a,b,d),'D':(d,transpose(b),a)}
                ok=0
                for pivot,(x,y,z) in swapped.items():
                    s = schur(x,y,z)
                    category_counter[f'{pivot}.checked'] += 1
                    loc = dict(N=N,k=k,r=r,pivot=pivot,pivot_matrix=x,original_small=list(h),H=d0)
                    if s is None:
                        category_counter[f'{pivot}.singular'] += 1
                        if n>=2:
                            first.setdefault(f'{pivot}.singular',loc)
                    else:
                        ok+=1
                        ds = determinant(s)
                        assert determinant(x)*ds==d0, loc
                        if nonhankel(s):
                            category_counter[f'{pivot}.nonhankel'] += 1
                            loc['schur'] = [[str(v) for v in row] for row in s]
                            first.setdefault(f'{pivot}.nonhankel',loc)
                if not ok:
                    category_counter['both_singular']+=1
                    first.setdefault('both_singular',dict(N=N,k=k,r=r,A=a,D=d,H=d0,smaller=list(h)))

print(json.dumps(dict(blocks_checked=dict(blocks_checked),product_matches=dict(product_matches),
                      product_reject=product_reject, collisions=collision, schur=dict(category_counter),
                      schur_examples=first),indent=2,sort_keys=True))
