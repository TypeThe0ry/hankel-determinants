#!/usr/bin/env python3
"""Factor reduced fractions; retain exact composite and probable-prime residuals."""
import argparse
import collections
import concurrent.futures
import csv
import functools
import math
from pathlib import Path
import subprocess


def read(path):
    with path.open() as f:
        return list(csv.DictReader(f, delimiter='\t'))


def product_tree(values):
    if len(values) == 1:
        return values[0], None, None
    mid = len(values)//2
    l, r = product_tree(values[:mid]), product_tree(values[mid:])
    return l[0]*r[0], l, r


def small_factors(n, tree):
    g = math.gcd(n, tree[0])
    if g == 1:
        return
    if tree[1] is None:
        yield g
    else:
        yield from small_factors(g, tree[1])
        yield from small_factors(g, tree[2])


def factor_word(n):
    p = subprocess.run(['factor', '--', str(n)], capture_output=True, text=True, timeout=3, check=True)
    key, values = p.stdout.strip().split(':')
    pp = [int(s) for s in values.split()]
    if int(key) != n or math.prod(pp) != n or len(pp)<2:
        raise ValueError((n,p.stdout))
    return pp


def main():
    ap=argparse.ArgumentParser()
    ap.add_argument('directory', type=Path)
    ap.add_argument('K', type=int, choices=[0,8])
    ap.add_argument('--bound', type=int, default=100000)
    args=ap.parse_args(); base=args.directory; K=args.K
    rows=read(base/f'coefficients_k0-{K}.tsv')
    D={(int(r['k']),int(r['n'])):abs(int(r['H'])) for r in read(base/f'hankel_k0-{K}.tsv')}
    prefix=f'k0-{K}'
    prime=[True]*(args.bound+1)
    prime[0]=prime[1]=False
    for p in range(2,math.isqrt(args.bound)+1):
        if prime[p]:
            prime[p*p::p]=[False]*((args.bound-p*p)//p+1)
    tree=product_tree([p for p in range(2,args.bound+1) if prime[p]])
    residuals=set()

    @functools.cache
    def strip(n):
        known=[]
        for p in small_factors(n,tree):
            while n%p==0:
                known.append(('P',p)); n//=p
        if n>1: residuals.add(n)
        return tuple(known), n

    def split(n, sources):
        for d in sources:
            g=math.gcd(n,d)
            if g>1:
                yield g
                n//=g
        if n>1:
            yield n

    fields=['b_num','b_den','c_num','c_den']
    splitrows=[]
    for row in rows:
        k,j=map(int,(row['k'],row['j']))
        h=lambda i:D[k,i]
        source={'b_num':[], 'b_den':[h(j),h(j+1)],'c_num':[h(j-1),h(j+1)] if j else [],'c_den':[h(j),h(j)]}
        result=[]
        for field in fields:
            v=row[field]
            if v=='NA' or v=='0': result.append(None); continue
            n=abs(int(v)); chunks=list(split(n,source[field])); assert math.prod(chunks)==n
            result.append((n,[strip(q) for q in chunks]))
        splitrows.append(result)

    def classify(numbers):
        if not numbers: return {}
        data='\n'.join(map(str,numbers))+'\n'
        p=subprocess.run([base.resolve()/'factor_small'],input=data,capture_output=True,text=True,check=True)
        results={}
        for n,line in zip(numbers,p.stdout.splitlines(),strict=True):
            parts=[(u.split(':')[0],int(u.split(':')[1])) for u in line.split()]
            assert math.prod(q for _,q in parts)==n
            results[n]=parts
        return results

    numbers=sorted(residuals)
    print(f'{prefix}: {len(numbers)} different residual chunks; sieve ≤ {args.bound}',flush=True)
    parts=[numbers[i:i+40] for i in range(0,len(numbers),40)]
    cache={}
    with concurrent.futures.ThreadPoolExecutor(max_workers=12) as pool:
        for result in pool.map(classify,parts): cache.update(result)
        target=sorted({q for factors in cache.values() for tag,q in factors if tag=='C' and q.bit_length()<=80})
        def bounded_factor(q):
            try: return q,factor_word(q)
            except subprocess.TimeoutExpired: return q,[]
        gnu=dict(pool.map(bounded_factor,target))
    post=classify(sorted({p for pp in gnu.values() for p in pp}))
    assert all(len(v)==1 and v[0][0]!='C' for v in post.values())
    print(f'{prefix}: bounded factor split {sum(bool(v) for v in gnu.values())}/{len(target)} chunks',flush=True)
    stats={}
    with (base/f'factorizations_{prefix}.tsv').open('w') as f:
        w=csv.writer(f,delimiter='\t',lineterminator='\n')
        w.writerow(['k','j']+[f'{field}_{s}' for field in fields for s in ('factors','status')])
        for row,items in zip(rows,splitrows,strict=True):
            result=[]
            k=int(row['k'])
            for field,item in zip(fields,items,strict=True):
                if item is None:
                    r=[row[field], 'undefined' if row[field]=='NA' else 'zero']
                else:
                    n,chunks=item
                    factors=collections.Counter()
                    for known,res in chunks:
                        factors.update(known)
                        for tag,q in cache.get(res,[]):
                            if tag=='C' and gnu.get(q):
                                for p in gnu[q]: factors.update(post[p])
                            else:
                                factors[tag,q]+=1
                    assert math.prod(p**e for (_,p),e in factors.items())==n
                    status='partial' if any(t=='C' for t,p in factors) else 'probable' if any(t=='PRP' for t,p in factors) else 'complete'
                    terms=[f'{p}' + (f'^{e}' if e>1 else '') if tag=='P' else f'{tag}({p})' + (f'^{e}' if e>1 else '') for (tag,p),e in sorted(factors.items(),key=lambda t:t[0][1])]
                    r=[' * '.join(terms) or '1',status]
                result+=r
                stats.setdefault((k,field),collections.Counter())[r[1]]+=1
            w.writerow([row['k'],row['j']]+result)
    with (base/f'factor_counts_{prefix}.tsv').open('w') as f:
        w=csv.writer(f,delimiter='\t',lineterminator='\n')
        totals=['complete','probable','partial','zero','undefined']
        w.writerow(['k','field',*totals])
        for (k,field),c in sorted(stats.items()): w.writerow([k,field,*[c[s] for s in totals]])
    print(f'{prefix}: verified reconstruction of all factor rows',flush=True)

if __name__=='__main__':
    main()
