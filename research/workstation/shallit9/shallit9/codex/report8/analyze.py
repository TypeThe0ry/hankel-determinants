#!/usr/bin/env python3
import argparse
from collections import Counter
import csv
from fractions import Fraction as Q
import gzip
import json
from math import gcd, isqrt, prod
from pathlib import Path
import re

J=512
K=8
FIELDS=('b_num','b_den','c_num','c_den')

def load(path):
    with path.open() as f:
        return list(csv.DictReader(f,delimiter='\t'))

def key(r):
    return int(r['k']),int(r['j'])

def v2(x):
    assert x!=0
    return (x & -x).bit_length()-1

def val(q):
    return v2(q.numerator)-v2(q.denominator)

def sign(x):
    return (x>0)-(x<0)

def test_prime(p):
    return p>=2 and all(p%d for d in range(2,isqrt(p)+1))

def rank_mod(rows,p):
    a=[[x%p for x in r] for r in rows]
    n=0
    for j in range(len(a[0])):
        i=next((i for i in range(n,len(a)) if a[i][j]),None)
        if i is None: continue
        a[i],a[n]=a[n],a[i]
        t=pow(a[n][j],-1,p)
        a[n]=[t*x%p for x in a[n]]
        for i in range(n+1,len(a)):
            if a[i][j]:
                c=a[i][j]
                a[i]=[(x-c*y)%p for x,y in zip(a[i],a[n])]
        n+=1
    return n

def detect(series):
    kernel=[]
    for e in range(6):
        block=2**e
        lines=[tuple(series[r+block*t] for t in range(16)) for r in range(block)]
        kernel+=lines
    return {'distinct_63_kernel_prefixes_length_16':len(set(kernel)),
            'rank_over_F_1009':rank_mod(kernel,1009)}

def letters(count):
    sigma={1:(1,2),2:(2,3),3:(1,4),4:(3,2)}
    result=[]
    for t in range(count):
        a=1
        for bit in f'{t:b}': a=sigma[a][int(bit)]
        result.append(a)
    return result

def independent_modular(a,k,p):
    # Scalar products in F_p, no exact H, b or c used to generate these.
    def L(poly,t): return sum(x*m for x,m in zip(poly,a[k+t:k+t+len(poly)]))%p
    previous=[]; current=[1]; prev_norm=1; H=[1]; b=[]; c=[None]
    for j in range(J+1):
        h=L(current,j)
        assert h,('modular zero',p,k,j)
        H.append(H[-1]*h%p)
        alpha=(L(current,j+1)*pow(h,-1,p)+(current[-2] if j else 0))%p
        beta=h*pow(prev_norm,-1,p)%p if j else 0
        b.append(alpha)
        if j: c.append(beta)
        nxt=[0]+current[:]
        for i,x in enumerate(current): nxt[i]=(nxt[i]-alpha*x)%p
        for i,x in enumerate(previous): nxt[i]=(nxt[i]-beta*x)%p
        previous,current,prev_norm=current,nxt,h
    return H,b,c

def moments_jacobi(b,c,p):
    # x P_j = P_(j+1) + b_j P_j + c_j P_(j-1).
    v=[1]+[0]*J
    for t in range(2*J+2):
        yield v[0]
        w=[0]*(J+1)
        for j in range(min(J,t)+1):
            w[j]+=b[j]*v[j]
            if j>0: w[j-1]+=c[j]*v[j]
            if j<J: w[j+1]+=v[j]
        v=[x%p for x in w]

def min_witnesses(H):
    result=[]; failures=[]
    for p in range(2,65538):
        if not test_prime(p): continue
        zeros=[next((n for n,d in enumerate(H[k][1:],1) if d%p==0),None) for k in range(K+2)]
        failures.append([p,*zeros])
        for k in range(len(result),K+2):
            if any(z is not None for z in zeros[:k+1]): break
            result.append(p)
        if len(result)==K+2: break
    assert len(result)==K+2
    return result,failures

def prev_table(base,H):
    old=base.parent/'hankel_n513_k4096.tsv.gz'
    count=0
    with gzip.open(old,'rt') as f:
        reader=csv.DictReader(f,delimiter='\t')
        for r in reader:
            k=int(r['k']); n=int(r['n'])
            if k<=K+1 and 1<=n<=J+1:
                assert int(r['H'])==H[k][n],(k,n)
                count+=1
    assert count==(K+2)*(J+1)
    return count

def main():
    ap=argparse.ArgumentParser()
    ap.add_argument('dir',type=Path)
    ap.add_argument('--cross-report2',action='store_true')
    args=ap.parse_args(); base=args.dir
    rows=load(base/'coefficients_k0-8.tsv')
    assert rows[:J+1]==load(base/'coefficients_k0-0.tsv')
    R={key(r):r for r in rows}
    assert len(rows)==len(R)==(K+1)*(J+1)
    b=[[Q(int(R[k,j]['b_num']),int(R[k,j]['b_den'])) for j in range(J+1)] for k in range(K+1)]
    c=[[None]+[Q(int(R[k,j]['c_num']),int(R[k,j]['c_den'])) for j in range(1,J+1)] for k in range(K+1)]
    for k,j in R:
        for name,q in (('b',b[k][j]),('c',c[k][j])):
            row=R[k,j]
            if q is None:
                assert all(row[name+'_'+s]=='NA' for s in ('num','den','sign','num_v2','den_v2'))
            else:
                assert (q.numerator,q.denominator,sign(q),v2(q.numerator),v2(q.denominator))==tuple(int(row[name+'_'+s]) for s in ('num','den','sign','num_v2','den_v2'))
    hrows=load(base/'hankel_k0-8.tsv')
    assert hrows[:J+2]==load(base/'hankel_k0-0.tsv')
    assert len(hrows)==(K+1)*(J+2)
    H=[[None]*(J+2) for _ in range(K+2)]
    for row in hrows:
        k,n=map(int,(row['k'],row['n']))
        h,hp=map(int,(row['H'],row['H_shift1']))
        for u,d in ((k,h),(k+1,hp)):
            assert d!=0 and H[u][n] in (None,d)
            H[u][n]=d
    for k in range(K+1):
        for j in range(J+1):
            assert H[k][j]*H[k][j+1]%b[k][j].denominator==0
            if j:
                q=c[k][j]
                assert H[k][j]**2%q.denominator==0
                assert H[k][j-1]*H[k][j+1]%q.numerator==0
                assert sign(q)==sign(H[k][j-1]*H[k][j+1])
                assert val(q)==v2(H[k][j-1])+v2(H[k][j+1])-2*v2(H[k][j])
    stats={}
    stats['general_denominator_sign_and_valuation_checks']={'b':len(R),'c':(K+1)*J}
    r=base/'shift_ratios.tsv'
    with r.open('w') as f:
        f.write('k\tj\tr_num\tr_den\te_num\te_den\n')
        for k in range(K+1):
            prev=None; vals=[]
            for j in range(J+1):
                rj=b[k][0] if j==0 else b[k][j]-c[k][j]/prev
                assert rj and rj==Q(H[k+1][j+1]*H[k][j],H[k][j+1]*H[k+1][j])
                ej=b[k][j]-rj
                f.write(f'{k}\t{j}\t{rj.numerator}\t{rj.denominator}\t{ej.numerator}\t{ej.denominator}\n')
                if j and k<K:
                    assert c[k+1][j]==c[k][j]*rj/prev
                    assert b[k+1][j-1]==b[k][j]+prev-rj
                vals.append(rj); prev=rj
    stats['shift_checks']={'r':(K+1)*(J+1),'b':K*J,'c':K*J}
    stats['k0']={}
    for name,seq,s in (('b',b[0],0),('c',c[0][1:],1)):
        v=[val(q) for q in seq]; sg=[sign(q) for q in seq]; d=[v2(q.denominator) for q in seq]
        groups={}
        for field,ser in (('sign',sg),('v2',v),('den_v2',d)):
            groups[field]={'kernel':detect(ser),'exact_periods_1_to_256':[p for p in range(1,257) if ser[:-p]==ser[p:]],
                           'power2_lag_equal':{p:sum(x==y for x,y in zip(ser,ser[p:])) for p in (2,4,8,16,32,64,128,256)}}
        stats['k0'][name]={'distinct':len(set(seq)),'abs_distinct':len(set(map(abs,seq))),
                           'positive_odd':sum(q>0 and (j+s)%2 for j,q in enumerate(seq)),
                           'positive_even':sum(q>0 and not (j+s)%2 for j,q in enumerate(seq)),
                           'den_v2_hist':dict(sorted(Counter(d).items())), 'v2_hist':dict(sorted(Counter(v).items())),
                           'den_only_power2_j':[j+s for j,q in enumerate(seq) if q.denominator>>d[j]==1],
                           'num_max_digits':max(len(str(abs(q.numerator))) for q in seq),
                           'den_max_digits':max(len(str(q.denominator)) for q in seq),
                           'block_stats':groups}
    with (base/'dyadic_boundaries.tsv').open('w') as f:
        f.write('k\tm\toffset\tj\tb\tb_sign\tb_v2\tc\tc_sign\tc_v2\n')
        for k in range(K+1):
            for m in range(1,10):
                for d in (-1,0,1):
                    j=2**m+d
                    if j<=J: f.write(f'{k}\t{m}\t{d}\t{j}\t{b[k][j]}\t{sign(b[k][j])}\t{val(b[k][j])}\t{c[k][j]}\t{sign(c[k][j])}\t{val(c[k][j])}\n')
    stats['compare']={}
    for k in range(K+1):
        A=c[k][1:]; B=c[0][1:]
        stats['compare'][k]={'first_b':str(b[k][0]),'first_c':str(c[k][1]),
                             'b_positive':sum(q>0 for q in b[k]),'c_positive':sum(q>0 for q in A),
                             'max_c_den_v2':max(v2(q.denominator) for q in A),
                             'max_b_den_v2':max(v2(q.denominator) for q in b[k]),
                             'b_equal_j':[j for j in range(J+1) if b[k][j]==b[0][j]],
                             'c_equal':sum(x==y for x,y in zip(A,B)),
                             'distinct_c':len(set(A)),
                             'c_reciprocal':sum(x*y==1 for x,y in zip(A,B)),
                             'c_opposite':sum(x==-y for x,y in zip(A,B)),
                             'c_abs_equal':sum(abs(x)==abs(y) for x,y in zip(A,B)),
                             'c_any_index_equal':len(set(A)&set(B)),
                             'c_sign_equal':sum(sign(x)==sign(y) for x,y in zip(A,B)),
                             'c_den_v2_equal':sum(v2(x.denominator)==v2(y.denominator) for x,y in zip(A,B)),
                             'c_v2_equal':sum(val(x)==val(y) for x,y in zip(A,B))}
    pmin,failures=min_witnesses(H)
    with (base/'prime_scan.tsv').open('w') as f:
        f.write('p\t'+'\t'.join(f'k{k}' for k in range(K+2))+'\n')
        for p,*z in failures: f.write(str(p)+'\t'+'\t'.join(str(n) if n else 'none' for n in z)+'\n')
    p=pmin[K]; a=letters(2*626+K+2)
    with (base/'certificate.tsv').open('w') as f:
        f.write('p\tk\tn\tH_mod_p\tH_next_k_mod_p\tb_n_minus_1_mod_p\tc_n_minus_1_mod_p\n')
        for pp,starts in ((p,range(K+1)),(pmin[0],range(1))):
            assert test_prime(pp)
            for k in starts:
                hm,bm,cm=independent_modular(a,k,pp)
                reduce=lambda q:(q.numerator*pow(q.denominator,-1,pp))%pp
                assert [a[k]*x%pp for x in moments_jacobi(bm,cm,pp)]==[x%pp for x in a[k:k+2*J+2]]
                for j in range(J+1):
                    assert hm[j+1]==H[k][j+1]%pp
                    assert bm[j]==reduce(b[k][j])
                    assert (j==0 or cm[j] and cm[j]==reduce(c[k][j]))
                    nxt=H[k+1][j+1]%pp
                    f.write(f'{pp}\t{k}\t{j+1}\t{hm[j+1]}\t{nxt}\t{bm[j]}\t{cm[j] if j else "NA"}\n')

    # Compute first zeros directly from moments modulo p, beyond this report's exact coefficient range.
    # This is a check on the scope of the finite prime invariant, not a search for integer zeros.
    def first_zero(k,p,limit):
        def L(poly,t): return sum(x*m for x,m in zip(poly,a[k+t:k+t+len(poly)]))%p
        prev=[]; curr=[1]; last=1
        for j in range(limit):
            h=L(curr,j)
            if not h: return j+1
            alpha=(L(curr,j+1)*pow(h,-1,p)+(curr[-2] if j else 0))%p
            beta=h*pow(last,-1,p)%p if j else 0
            nxt=[0]+curr[:]
            for i,x in enumerate(curr): nxt[i]=(nxt[i]-alpha*x)%p
            for i,x in enumerate(prev): nxt[i]=(nxt[i]-beta*x)%p
            prev,curr,last=curr,nxt,h
        return None
    beyond=[]
    with (base/'certificate_limits.tsv').open('w') as f:
        f.write('p\tk\tfirst_zero_n\n')
        for pp,k,n in ((pmin[0],0,552),(p,5,522),(p,2,623),(p,6,626)):
            assert first_zero(k,pp,n)==n
            beyond.append([pp,k,n]); f.write(f'{pp}\t{k}\t{n}\n')
    stats['certificate']={'minimum_common_prime_k0_to_k':pmin,'chosen_prime':p,'nozero_H_and_c':True,
                          'H_checks':(K+2)*(J+1),'c_checks':(K+2)*J,
                          'recovered_moments':(K+2)*(2*J+2),'first_zero_beyond_window':beyond}
    # Re-read all factor tables independently and verify multiplication, status and 2-adic valuations.
    F=load(base/'factorizations_k0-8.tsv')
    assert F[:J+1]==load(base/'factorizations_k0-0.tsv'); assert len(F)==len(rows)
    totals=Counter(); pattern=re.compile(r'(?:([A-Z]+)\((\d+)\)|(\d+))(?:\^(\d+))?')
    for x,y in zip(rows,F,strict=True):
        assert key(x)==key(y)
        for field in FIELDS:
            f,s=(y[field+'_'+t] for t in ('factors','status'))
            totals[s]+=1
            if x[field]=='NA': assert (f,s)==('NA','undefined'); continue
            n=abs(int(x[field])); factors=[]; tags=set()
            for a in f.split(' * '):
                m=pattern.fullmatch(a); assert m,a
                t,tagged,plain,e=m.groups(); factors.append(int(tagged or plain)**int(e or 1)); tags.add(t)
            assert prod(factors)==n and sum(v2(q) for q in factors)==v2(n)
            assert s==('partial' if 'C' in tags else 'probable' if 'PRP' in tags else 'complete')
    stats['factor_field_totals']=dict(totals)
    if args.cross_report2: stats['report2_exact_overlap']=prev_table(base,H)
    with (base/'summary.json').open('w') as f: json.dump(stats,f,ensure_ascii=False,indent=2); f.write('\n')
    print(f'{len(R)} reduced coefficient rows; {len(F)} factor rows; prime={p}; recovered moments={(K+2)*(2*J+2)}; prior exact H matches={stats.get("report2_exact_overlap","skipped")}')

if __name__=='__main__':
    main()
