# Section 9, Theorem 9.1 ("zeros for every digit"): usage  python3 check_every_digit.py B N
# (1) for 2<=b<=B and every digit a, the minors mu_k, mu_k' of T(z)=(zP^Z+K^Z)J and T'(z)=(zP^Z+K^Z+ww^T)J
#     (rows 0..l-1-k, columns k..l-1, l=b-1) vanish identically for k in I(b,a)=[a+2,b-a-3] u [b-a+1,a-2];
# (2) for n<=N, det H_n = 0 (mod 10^9+7, a necessary condition) whenever n-1 has leading digit in [1,a-2] (or in [a+2,b-3] if a>=2) or a digit in I(b,a).
import sys, sympy as sp, flint
from identities import data
B,N=int(sys.argv[1]),int(sys.argv[2]); z=sp.symbols('z')
bad=0; nmin=0; npred=0
for b in range(2,B+1):
    for a in range(1,b):
        I=set(range(a+2,b-a-2))|set(range(b-a+1,a-1)); l=b-1
        if I:
            PD,KD,PZ,KZ,w=data(b,a)
            J=sp.Matrix(l,l,lambda i,j:1 if i+j==l-1 else 0)
            T=(z*PZ+KZ)*J; T1=(z*PZ+KZ+w*w.T)*J
            for k in I:
                for M in (T,T1):
                    nmin+=1
                    if sp.expand(M[0:l-k,k:l].det())!=0: bad+=1; print('minor FAIL',b,a,k)
        def c(m):
            t=0
            while m: t+=(m%b==a); m//=b
            return t
        cs=[c(s) for s in range(2*N)]
        for n in range(1,N+1):
            m=n-1; ds=[]
            while m: ds.append(m%b); m//=b
            if not ds or 1<=ds[-1]<=a-2 or (a>=2 and a+2<=ds[-1]<=b-3) or any(d in I for d in ds):
                npred+=1
                if flint.nmod_mat(n,n,[cs[i+j] for i in range(n) for j in range(n)],1000000007).det()!=0:
                    bad+=1; print('det FAIL',b,a,n)
# (3) second statement: 2a*<=b-3, e in {a*+1,b-2-a*}: mu'_k=mu_k for k=a*+1, and det H_{m'+1}=0 => det H_{bm'+e+1}=0 (mod p), n<=130
nclos=0
for b in range(4,B+1):
    for a in range(1,b):
        s_=min(a,b-1-a)
        if 2*s_>b-3: continue
        l=b-1; PD,KD,PZ,KZ,w=data(b,a)
        J=sp.Matrix(l,l,lambda i,j:1 if i+j==l-1 else 0)
        T=(z*PZ+KZ)*J; T1=(z*PZ+KZ+w*w.T)*J; k=s_+1
        nmin+=1
        if sp.expand(T[0:l-k,k:l].det()-T1[0:l-k,k:l].det())!=0: bad+=1; print('boundary minor FAIL',b,a)
        def c(m):
            t=0
            while m: t+=(m%b==a); m//=b
            return t
        cs=[c(s) for s in range(400)]
        isz=lambda n: flint.nmod_mat(n,n,[cs[i+j] for i in range(n) for j in range(n)],1000000007).det()==0
        for n0 in range(1,131//b+2):
            for e in {s_+1,b-2-s_}:
                n=(n0-1)*b+e+1
                if n<=130 and isz(n0):
                    nclos+=1
                    if not isz(n): bad+=1; print('closure FAIL',b,a,n)
print('second statement: %d implications checked'%nclos)
print('b<=%d: %d minors checked, %d predicted zeros n<=%d checked, failures: %d'%(B,nmin,npred,N,bad))
