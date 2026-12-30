from flint import fmpq_mat, fmpq
import sys
def run(b,Nmax):
    c=b-1
    def s(m):
        t=0
        while m>0: t+=m%b; m//=b
        return t
    def inD(n):
        if n<0: return False
        while n:
            if n%b not in (0,b-1): return False
            n//=b
        return True
    def G(N):
        return fmpq_mat(N,N,[s(i+j+1) for i in range(N) for j in range(N)]).inv()
    def gram(N):
        g=G(N); one=[sum(g[i,j] for j in range(N)) for i in range(N)]
        return sum(one), one[0], one[1], g[0,0],g[0,1],g[1,1]
    for q in range(1,200):
        if not inD(q): continue
        if b*q+2>Nmax: break
        f0,p0,_,_,_,_=gram(b*q); kap=p0/f0
        P,psM,_,_,_,_=gram(b*q+1)
        fN,psN,psNp,x,y,z=gram(b*q+2)
        a=psNp; d=f0-P; L=(kap*P-psM)/(kap*P)
        mN=x*z-y*y
        lhs=2*kap*L*L*P*(P+d); rhs=a*(L*L*P+4*d*(L-1))
        print(b,q,'fN',fN,'psN==-a',psN==-a,'a/(kP)=%.4f'%float(a/(kap*P)),'L=%.4f'%float(L),'d/P=%.4f'%float(d/P),'ratio lhs/rhs=%.4f'%float(lhs/rhs),'mN>0',mN>0, 'suff',float(a/(kap*P*L*L/(2*(L-1)))))
        sys.stdout.flush()
for b in (5,6,7,8,9): run(b,260)
