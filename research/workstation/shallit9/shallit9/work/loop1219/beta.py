import sys; sys.path.insert(0,'.')
from h import *
from flint import nmod_mat, nmod_poly
a=seq(1<<13); x=[c&1 for c in a]
def rk(n,k): return nmod_mat(n,n,[x[k+i+j] for i in range(n) for j in range(n)],2).rank()
def window(p):
    # mod-2 window containing (n=p,k=p): find top row l = largest n'<p with H_{n'}(k') odd along m=const (m=k+n-1)
    m=2*p-1
    n=p
    while n>0 and rk(n,m-n+1)<n: n-=1
    l=n; n0=l+1
    # horizontal extent on row n0
    mL=m
    while rk(n0,mL-1-n0+1)<n0: mL-=1
    mR=m
    while rk(n0,mR+1-n0+1)<n0: mR+=1
    return l,mL,mR-mL+1
for j in range(3,10):
    p=2**j; l,m0,g=window(p)
    k=m0-l   # recurrence valid for y in [m0-l, m0+g-1]
    A=nmod_mat(l,l,[x[k+i+s] for i in range(l) for s in range(l)],2); b=nmod_mat(l,1,[x[k+i+l] for i in range(l)],2)
    q=[int(c) for c in A.solve(b).entries()]+[1]
    # verify
    ys=range(m0-l,m0+g)
    assert all(sum(q[s]*x[y+s] for s in range(l+1))%2==0 for y in ys)
    Q=nmod_poly(q,2)
    c=[sum(q[s]*a[y+s] for s in range(l+1))//2 for y in ys]            # (Q*a)/2 integer
    beta=[sum(q[s]*c[i+s] for s in range(l+1))%2 for i in range(len(c)-l)]
    fac=Q.factor()
    print('j',j,'p',p,'l',l,'m0',m0,'g',g,'Q(1) mod 2:',sum(q)%2,'Q factors:',[(str(f),e) for f,e in fac[1]][:4],'#factors',len(fac[1]))
    print('   beta (len %d):'%len(beta),''.join(map(str,beta)))
