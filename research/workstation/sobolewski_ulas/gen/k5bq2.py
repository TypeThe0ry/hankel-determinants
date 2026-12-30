from flint import fmpq_mat
import sys
for b in (5,6,7,8):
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
    for q in range(1,40):
        if not inD(q): continue
        M=b*q; N=M+2
        if N>150: break
        HM=H(M); GM=HM.inv(); GN=H(N).inv()
        C=fmpq_mat(M,2,[s(i+M+1+l) for i in range(M) for l in range(2)])
        Dm=fmpq_mat(2,2,[s(M+k+M+1+l) for k in range(2) for l in range(2)])
        S=Dm-C.transpose()*GM*C; dS=S.det()
        W=fmpq_mat(q,q,[w(i+j+1) for i in range(q) for j in range(q)]); Wi=W.inv()
        eta=[-Wi[j,0]/c for j in range(q)]; kap=-sum(eta)
        tau=-c*sum(w(q+j+1)*eta[j] for j in range(q))
        a=-GN[0,0]*0  # placeholder
        u=[sum(GN[i,j] for j in range(N)) for i in range(N)]
        a=u[1]; g=1/u[M+1]
        assert u[0]==-a and u[M]==-u[M+1] and tau==-a*g
        m=GN[0,0]*GN[1,1]-GN[0,1]**2
        F=a*a*g**4-2*kap*a*g*g*(S[0,0]-S[1,1])-4*kap**2*dS
        assert m==a*a/dS*F, (b,q)
        print(b,q,'m>0:',m>0,' terms a^2g^4, -2kag^2(S00-S11), -4k^2detS:',float(a*a*g**4),float(-2*kap*a*g*g*(S[0,0]-S[1,1])),float(-4*kap**2*dS))
    sys.stdout.flush()
