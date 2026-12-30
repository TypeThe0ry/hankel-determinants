from flint import fmpq_mat, fmpq
import sys
for b in (5,6,7):
    c=b-1
    def s(m):
        t=0
        while m>0: t+=m%b; m//=b
        return t
    def w(m):
        k=1
        while m%b==0: m//=b; k+=1
        return k
    def inD(n):
        if n<0: return False
        while n:
            if n%b not in (0,b-1): return False
            n//=b
        return True
    H=lambda N: fmpq_mat(N,N,[s(i+j+1) for i in range(N) for j in range(N)])
    ok=0
    for q in range(1,40):
        if not (inD(b*q) or inD(b*q-1)): continue
        N=b*q
        if N+1>140: break
        HN=H(N); G=HN.inv(); hN=HN.det()
        W=fmpq_mat(q,q,[w(i+j+1) for i in range(q) for j in range(q)]); Wi=W.inv()
        eta=[-Wi[j,0]/c for j in range(q)]; kap=-sum(eta)
        phib=sum(G[i,j] for i in range(N) for j in range(N)); c0=kap**2*phib
        assert G[0,0]==c0 and G[0,1]==c0 and G[1,1]==c0
        tau=-c*sum(w(q+j+1)*eta[j] for j in range(q))
        Hp=H(N+1); Gp=Hp.inv(); sp=Hp.det()/hN
        mp=Gp[0,0]*Gp[1,1]-Gp[0,1]**2
        assert mp==c0*tau**2/sp and mp<0 and tau!=0,(b,q)
        Hm=H(N-1); Gm=Hm.inv(); sm=hN/Hm.det()
        mm=Gm[0,0]*Gm[1,1]-Gm[0,1]**2
        assert mm==-c0*sm*eta[q-1]**2 and mm<0,(b,q)
        ok+=1
    print('b=%d: neighbour formulas verified at %d values of q'%(b,ok)); sys.stdout.flush()
