# local arithmetic at t = 2*zeta + eps over F_p, precision P
import sys
from functools import lru_cache
sys.setrecursionlimit(100000)
class Loc:
    def __init__(s,p,z,P): s.p=p; s.z=z; s.P=P; s.t=(0,[ (2*z)%p,1]+[0]*(P-2))
    def norm(s,v,c):
        p=s.p; i=0
        while i<len(c) and c[i]%p==0: i+=1
        if i==len(c): return None   # zero to precision
        c=[x%p for x in c[i:]]; c=c+[None]*0
        return (v+i,c)   # shorter list = reduced precision
    def mul(s,a,b):
        if a is None or b is None: return None
        n=min(len(a[1]),len(b[1])); p=s.p
        c=[sum(a[1][i]*b[1][k-i] for i in range(k+1))%p for k in range(n)]
        return (a[0]+b[0],c)
    def add(s,a,b,sgn=1):
        if a is None and b is None: return None
        if a is None: return (b[0],[(sgn*x)%s.p for x in b[1]])
        if b is None: return a
        v=min(a[0],b[0]); 
        # absolute precision
        pa=a[0]+len(a[1]); pb=b[0]+len(b[1]); pr=min(pa,pb)
        c=[0]*(pr-v)
        for i,x in enumerate(a[1]):
            if a[0]+i<pr: c[a[0]+i-v]+=x
        for i,x in enumerate(b[1]):
            if b[0]+i<pr: c[b[0]+i-v]+=sgn*x
        r=s.norm(v,c)
        if r is None: raise ArithmeticError('precision lost')
        return r
    def scal(s,a,k):
        if a is None: return None
        return (a[0],[(x*k)%s.p for x in a[1]])
    def pw(s,a,e):
        r=(0,[1]+[0]*(s.P-1)); b=a
        while e:
            if e&1: r=s.mul(r,b)
            b=s.mul(b,b); e>>=1
        return r
def run(d,p,N,P=10):
    # find primitive d-th root of unity mod p
    g=next(g for g in range(2,p) if all(pow(g,(p-1)//q,p)!=1 for q in set(f for f in range(2,p) if (p-1)%f==0 and all(f%r for r in range(2,int(f**.5)+1)))))
    z=pow(g,(p-1)//d,p); L=Loc(p,z,P); inv2=pow(2,p-2,p)
    t=L.t
    def tp(e): return L.pw(t,e)
    from su import direct
    @lru_cache(maxsize=None)
    def u_of(k,j):
        x=L.scal(tp(k+1+j),pow(inv2,j,p)); return L.add(x,L.scal(tp(k),2),-1)
    @lru_cache(maxsize=None)
    def hg(n,j):
        k=(n-1).bit_length()-1
        if n<5:
            # direct via exact polys then localize
            from flint import fmpq_poly, fmpq
            T=fmpq_poly([0,1])
            if n==1: w=[fmpq_poly([1]),T**(1+j)*fmpq(1,2**j)]+[fmpq_poly([0])]*3
            else: w=[T**i for i in range(k+1)]+[T**(k+1+j)*fmpq(1,2**j)]+[fmpq_poly([0])]*3
            out=[]
            for q in direct(n,w):
                # Taylor expand at 2z mod p
                cs=[ (int(c.p)*pow(int(c.q),p-2,p))%p for c in q.coeffs()]
                acc=None
                for i,c in enumerate(cs):
                    if c: acc=L.add(acc,L.scal(tp(i),c)) if acc is not None else L.scal(tp(i),c)
                out.append(acc)
            return tuple(out)
        u=u_of(k,j); wk2=tp(2*k); sg=(-1)**n
        if n<=3*2**(k-1):
            m=2**(k+1)-n+1; h,g=hg(m,0); e=2*n-2**(k+1)-1
            inner=L.add(L.scal(L.mul(wk2,g),sg), L.mul(u,h), -1) if (g is not None or h is not None) else None
            return (L.scal(L.mul(L.pw(u,e-1),inner),sg), L.scal(L.mul(L.pw(u,e),g),sg))
        else:
            m=n-2**k; h,g=hg(m,j+1); c=pow(2,2*n-3*2**k-1,p)
            inner=L.add(L.mul(u,h), L.scal(L.mul(wk2,g),sg))
            return (L.scal(L.mul(L.pw(u,2**k-1),inner),c), L.scal(L.mul(L.pw(u,2**k),g),c))
    res={}
    for n in range(2,N+1):
        try:
            h,g=hg(n,0); res[n]=(h[0] if h else None, g[0] if g else None)
        except ArithmeticError: res[n]=('?','?')
    return res
def Aset(d,N):
    S=set()
    l=d+1
    while 2**l - 2**l <= N and 2**(l-1)<=2*N:
        q,r=divmod(l,d)
        if r==0: q-=1; r=d
        z=2**r*(2**(q*d)-1)//(2**d-1)-(2 if r<d else 1)
        s=1
        while 2**l*s - z <= N:
            for i in range(-z,z+2):
                if 1<=2**l*s+i<=N: S.add(2**l*s+i)
            s+=2
        l+=1
    return S
if __name__=="__main__":
    d=int(sys.argv[1]); p=int(sys.argv[2]); N=int(sys.argv[3])
    res=run(d,p,N); A=Aset(d,N)
    bad=[n for n in range(2,N+1) if res[n][0]=='?' ]
    mism=[n for n in range(2,N+1) if res[n][0]!='?' and ((res[n][0] is None or res[n][0]>0)!=(n in A))]
    print('d',d,'p',p,'N',N,'precision-lost',len(bad),bad[:10],'mismatch with A_d:',len(mism),mism[:20])
    nz=[n for n in range(2,N+1) if n not in A]; print('nonzero set size',len(nz),nz[:60])
    import pickle; pickle.dump(res,open('loc_%d_%d.pkl'%(d,p),'wb'))
