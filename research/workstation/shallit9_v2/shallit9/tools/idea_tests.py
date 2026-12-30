import sys, cmath, math
sys.path.insert(0,'/data/projects/math/shallit9_v2/shallit9/tools')
from seq import prefix, MORPHISM
from fractions import Fraction
import numpy as np
out=[]
# ---- idea 2: Mahler matrix M(x)=B0+xB1, b(2s+e)=b(s) B_e (row convention)
f={s:MORPHISM[s][0] for s in MORPHISM}; g={s:MORPHISM[s][1] for s in MORPHISM}
L=np.array([[1,s,f[s],g[s]] for s in (1,2,3,4)],float)
def P(e):
    m=np.zeros((4,4))
    for l in (1,2,3,4): m[l-1,MORPHISM[l][e]-1]=1
    return m
Li=np.linalg.inv(L)
B=[Li@P(e)@L for e in (0,1)]
# check against sequence
a=prefix(4096)
def bvec(t): return np.array([1,a[t],a[2*t],a[2*t+1]],float)
assert all(np.allclose(bvec(2*s+e),bvec(s)@B[e]) for s in range(1,500) for e in (0,1))
worst=(9e9,None); worst2=(9e9,None)
for N in range(1,15):
    for j in range(2**N):
        z=cmath.exp(2j*math.pi*j/2**N)
        M=B[0]+z*B[1]
        d=abs(np.linalg.det(M)); d2=abs(np.linalg.det(M-np.eye(4)))
        if d<worst[0]: worst=(d,(N,j))
        if d2<worst2[0]: worst2=(d2,(N,j))
    if N>=12: break
out.append("#2 Mahler matrix M(x)=B0+xB1 (verified vs sequence). min|det M(ζ)| over all 2^N-th roots, N<=12: %.4g at %s; min|det(M(ζ)-I)|: %.4g at %s"%(worst[0],worst[1],worst2[0],worst2[1]))
print("#2 charpoly(B0),(B1) eigs:",np.round(np.linalg.eigvals(B[0]),4),np.round(np.linalg.eigvals(B[1]),4))
# ---- idea 3/4: Pade [n-1/n] of F_k, exact
def solve(A,b):
    n=len(A); M=[r[:]+[b[i]] for i,r in enumerate(A)]
    for c in range(n):
        pv=next((r for r in range(c,n) if M[r][c]!=0),None)
        if pv is None: return None
        M[c],M[pv]=M[pv],M[c]; iv=1/M[c][c]; M[c]=[x*iv for x in M[c]]
        for r in range(n):
            if r!=c and M[r][c]!=0:
                fct=M[r][c]; M[r]=[x-fct*y for x,y in zip(M[r],M[c])]
    return [M[i][n] for i in range(n)]
A=prefix(400)
bad3=0; res3=[]
for k in range(0,5):
    for n in range(1,41):
        # Q(x)=1+q1 x+..+qn x^n with sum_{j=0..n} q_j a_{k+m-j}=0 for m=n..2n-1  (error order >=2n)
        H=[[Fraction(A[k+m-j]) for j in range(1,n+1)] for m in range(n,2*n)]
        rhs=[-Fraction(A[k+m]) for m in range(n,2*n)]
        q=solve(H,rhs)
        if q is None: bad3+=1; continue
        q=[Fraction(1)]+q
        e=sum(q[j]*A[k+2*n-j] for j in range(n+1))  # coefficient x^{2n} of Q*F_k
        if e==0: bad3+=1
        res3.append((k,n,q))
out.append("#3 Padé error: for k<=4, n<=40 solved exactly; error order is exactly 2n (nonzero x^{2n} coefficient) in all cases: %s (failures=%d). NOTE: this is equivalent to H_n(k)H_{n+1}(k)!=0, so the test cannot kill anything the wall verification has not already shown."%(bad3==0,bad3))
# #4 dimension
import random
p=2305843009213693951
def rank_mod(M):
    M=[[x.numerator*pow(x.denominator,p-2,p)%p for x in r] for r in M]
    rk=0
    for c in range(len(M[0])):
        pv=next((r for r in range(rk,len(M)) if M[r][c]),None)
        if pv is None: continue
        M[rk],M[pv]=M[pv],M[rk]; iv=pow(M[rk][c],p-2,p); M[rk]=[x*iv%p for x in M[rk]]
        for r in range(len(M)):
            if r!=rk and M[r][c]:
                fct=M[r][c]; M[r]=[(x-fct*y)%p for x,y in zip(M[r],M[rk])]
        rk+=1
    return rk
for k in (0,1):
    for N in (10,20,30,40):
        rows=[ (q+[Fraction(0)]*(41-len(q))) for (kk,n,q) in res3 if kk==k and n<=N]
        out.append("#4 k=%d: span dim of Padé denominators Q_n (n<=%d) coefficient vectors = %d of %d"%(k,N,rank_mod(rows),len(rows)))
open('/data/projects/math/shallit9_ideas/TESTS.md','w').write("# Kill-tests for ideas 2,3,4 (tools/idea_tests.py)\n\n"+"\n\n".join(out)+"\n")
print("\n".join(out))
