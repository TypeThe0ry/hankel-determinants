from flint import fmpq_mat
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
    def gram(k,N):
        g=fmpq_mat(N,N,[s(i+j+k) for i in range(N) for j in range(N)]).inv()
        one=[sum(g[i,j] for j in range(N)) for i in range(N)]
        return sum(one), one[0], g[0,0]
    cnt=0
    for q in range(0,200):
        if not inD(q): continue
        cases=[]
        if b>=6: cases+= [('bq+2',b*q+2,b*q+1)] if q>=1 else []
        cases+=[('b(q+1)+1',b*(q+1)+1,b*(q+1))]
        if q>=1: cases+=[('bq-3',b*q-3,b*q-2)]
        if b>=6 and b*q+b-4>=2: cases+=[('bq+b-4',b*q+b-4,b*q+b-3)]
        for lab,m,mp in cases:
            if max(m,mp)>Nmax: continue
            f,p,x=gram(3,m); fp,pp,xp=gram(3,mp)
            assert f==0 and p<0 and x<0 and fp>0, (b,q,lab,f,p,x,fp)
            cnt+=1
    print('b=%d: chihat<0, phihat=0, psihat<0, phihat(nbr)>0 at %d orders'%(b,cnt)); sys.stdout.flush()
for b in (5,6,7,8,9): run(b,260)
