# Periodic words: for a binary word u (first bit 1, last bit != first bit), the run data of n-1=u^j is periodic,
# so R_n = (block sum) * geometric factor.  Q_u(t) = numerator of sum_{i<L} t^{-i} * 2^{r_i}/(t^{r_i}-2^{r_i}).
# Check directly (no run formula): det[s_t(i+j)]_{n} = 0 mod p at roots of Q_u mod p.
import sympy as sp
from flint import nmod_mat
t=sp.symbols('t')
def Q(u):
    L=len(u); r=[]
    for i,c in enumerate(u):
        r.append(1 if i==0 or u[i-1]!=c else r[-1]+1)
    r[0]=1
    e=sum(t**(-i)*2**ri/(t**ri-2**ri) for i,ri in enumerate(r))
    num=sp.factor(sp.numer(sp.together(e)))
    return num
def st(m,tv,p):
    s=0;pw=1
    while m:
        if m&1: s=(s+pw)%p
        pw=pw*tv%p; m>>=1
    return s
for u in ('10','110','100','1100','1110','1000','11010','10110','111000'):
    q=Q(u); res=[]
    for f,e in sp.factor_list(q)[1]:
        if f.has(t) and sp.degree(f,t)>=1:
            ok=None
            for p in sp.primerange(10**6,10**6+3000):
                rts=sp.Poly(f,t,modulus=p).ground_roots() if False else [a for a in sp.polys.polyroots.roots(sp.Poly(f,t,modulus=p)) ] if False else None
                break
            # find root mod p by gcd with t^p - t (use sympy ground roots via factor)
            fp=sp.Poly(f,t)
            for p in map(int,sp.primerange(1009,3000)):
                cs=[int(c)%p for c in fp.all_coeffs()]
                rt=[x for x in range(3,p) if sum(c*pow(x,len(cs)-1-i,p) for i,c in enumerate(cs))%p==0]
                if rt:
                    tv=rt[0]; out=[]
                    for j in (1,2,3):
                        n=int(u*j,2)+1
                        if n>260: break
                        M=nmod_mat(n,n,[st(i+k,tv,p) for i in range(n) for k in range(n)],p)
                        out.append((n,M.rank()<n))
                    ok=(p,out); break
            res.append((sp.sstr(f),ok))
    print(u,res)
