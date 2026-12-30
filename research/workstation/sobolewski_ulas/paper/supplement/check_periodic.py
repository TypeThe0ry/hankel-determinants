# Proposition (periodic families): for a binary word u (first letter 1, last letter 0) the numerator Q_u(t) of
#   B_u(t) = sum_{i<L} 2^{rho_i} t^{-i} / (t^{rho_i} - 2^{rho_i})
# is computed, and for each irreducible factor f (other than t-2) a root of f modulo a prime p is found;
# then det[s_t(i+j)]_{i,j<n} mod p is computed DIRECTLY (no run formula) for n-1 = u^j, j = 1,2,3 (n <= 260).
import sympy as sp
from flint import nmod_mat
t=sp.symbols('t')
def Q(u):
    rho=[]
    for i,c in enumerate(u):
        rho.append(1 if i==0 or u[i-1]!=c else rho[-1]+1)
    e=sum(t**(-i)*2**r/(t**r-2**r) for i,r in enumerate(rho))
    return sp.factor(sp.numer(sp.together(e)))
def st(m,tv,p):
    s=0;pw=1
    while m:
        if m&1: s=(s+pw)%p
        pw=pw*tv%p; m>>=1
    return s
bad=0
for u in ('10','110','100','1100','1110','1000','11010','10110','111000'):
    for f,e in sp.factor_list(Q(u))[1]:
        if f==t-2: continue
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
                    z=M.rank()<n; out.append((n,z)); bad+= (not z)
                print('u =',u,'| factor',sp.sstr(f),'| p =',p,'t =',tv,'| (n, singular):',out); break
print('failures:',bad)
