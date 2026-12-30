# Checks Proposition Wt: recursion formulas for D^(t)_n(c)=det([nu(i+j+t+1)]+cU), 1<=t<=b-1,
# and the classification of the nonsingular orders.
import sys, time
from flint import fmpz_mat
T0=time.time()
def mk(b):
    def nu(x):
        k=0
        while x%b==0: x//=b;k+=1
        return k
    def inD(x):
        if x<0: return False
        while x:
            if x%b not in (0,b-1): return False
            x//=b
        return True
    return nu,inD
def bord(A,rows,cols):
    # det [A_{rows x cols} | 1] with rows=cols+1
    return fmpz_mat(rows,rows,[(A(i,j) if j<cols else 1) for i in range(rows) for j in range(rows)]).det()
def DS(f,n):
    if n==0: return 1,0
    A=fmpz_mat(n,n,[f(i,j) for i in range(n) for j in range(n)])
    d=A.det()
    B=fmpz_mat(n+1,n+1,[(A[i,j] if i<n and j<n else (0 if i==n and j==n else 1)) for i in range(n+1) for j in range(n+1)])
    return d,-B.det()
def run(b,N):
    nu,inD=mk(b)
    W=lambda i,j:1+nu(i+j+1); W1=lambda i,j:1+nu(i+j+2)
    Q=N//b+3
    D=[DS(W,p) for p in range(Q)]; D1=[DS(W1,p) for p in range(Q)]
    G=[bord(W,p+1,p) for p in range(Q)]; G1=[bord(W1,p+1,p) for p in range(Q)]
    for t in range(1,b):
        for n in range(0,N):
            q,r=divmod(n,b)
            Nt=lambda i,j:nu(i+j+t+1)
            d,s=DS(lambda i,j:Nt(i,j)+1,n)   # D(1), S ; D(c)=D(1)+(c-1)S -> D(0)=d-s, coefficient of c = s
            c0=d-s; c1=s
            def P(x,e): return x**e
            if r==0:
                Dq,Sq=D[q]; Eq,Tq=D1[q]
                f0=P(Dq,b-t)*P(Eq,t); f1=P(Dq,b-t-1)*P(Eq,t-1)*((b-t)*Sq*Eq+t*Dq*Tq)
            elif r==b-t:
                Dq,Sq=D[q+1]; Eq,Tq=D1[q]
                f0=P(Dq,b-t)*P(Eq,t); f1=P(Dq,b-t-1)*P(Eq,t-1)*((b-t)*Sq*Eq+t*Dq*Tq)
            elif t<=b-2 and r==1:
                f0=0; f1=P(D[q][0],b-2-t)*P(D1[q][0],t)*G[q]**2
            elif t<=b-2 and r==b-t-1:
                f0=0; f1=P(D[q+1][0],b-2-t)*P(D1[q][0],t)*G[q]**2
            elif t>=2 and r==b-t+1:
                f0=0; f1=P(D[q+1][0],b-t)*P(D1[q][0],t-2)*G1[q]**2
            elif t>=2 and r==b-1:
                f0=0; f1=P(D[q+1][0],b-t)*P(D1[q+1][0],t-2)*G1[q]**2
            else:
                f0=0; f1=0
            ok = (c0==f0 and c1==f1) or (c0==-f0 and c1==-f1)
            assert ok,(b,t,n,c0,c1,f0,f1)
            pred = (r==0 and (inD(q) or inD(q-1))) or (r==b-t and (inD(q) or inD(q+1))) \
                or (t<=b-2 and r in (1,b-t-1) and inD(q)) or (t>=2 and r in (b-t+1,b-1) and (inD(q) or inD(q+1)))
            assert (d!=0)==pred,(b,t,n)
            if d!=0: assert s*d>=0
            if t<=3: assert (d!=0)==any(inD(n+x) for x in range(-1,t+1)),(b,t,n,'window')
    print('b',b,'N',N,'ok',round(time.time()-T0,1),'s',flush=True)
for b,N in ((3,90),(4,90),(5,80),(6,70),(7,70),(8,60),(9,60)): run(b,N)
print('all checks passed')
