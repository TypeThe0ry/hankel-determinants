import sys, itertools
from flint import fmpz_mat
b=int(sys.argv[1]); QM=int(sys.argv[2]); c=b-1
def s(m):
    t=0
    while m>0: t+=m%b; m//=b
    return t
def w(m):
    k=1
    while m%b==0: m//=b;k+=1
    return k
def inD(n):
    if n<0: return False
    while n:
        if n%b not in (0,b-1): return False
        n//=b
    return True
def dS(n,f):
    if n<=0: return (1,0)
    M=fmpz_mat(n,n,[f(i+j) for i in range(n) for j in range(n)]); D=int(M.det())
    return D,int((M+fmpz_mat(n,n,[1]*(n*n))).det())-D
def bord(q,f):
    if q==0: return 1
    return int(fmpz_mat(q+1,q+1,[(f(i+j) if j<q else 1) for i in range(q+1) for j in range(q+1)]).det())
H=lambda x:s(x+1); Wf=lambda x:w(x+1)
res={}
for q in range(1,QM+1):
    if not inD(q): continue
    h,T=dS(q,H); h1,T1=dS(q+1,H); D,S=dS(q,Wf); D1,S1=dS(q+1,Wf); G=bord(q,Wf); ga=bord(q,H)
    g0=bord(b*q,H); gb=bord(b*q+b-1,H); G0=bord(b*q,Wf); Gb=bord(b*q+b-1,Wf)
    # candidates for gamma_{bq}
    c0=[(a,e,sg) for a in range(3) for e in range(3) for sg in (1,-1) if abs(g0)==abs(c**((b-1)*q)*D**(b-2)*(c**a*D*ga+sg*c**e*G*T))]
    cb=[(nm,a,e,sg) for nm,(u,v) in {'D1ga,GT1':(D1*ga,G*T1),'Dga,GT1':(D*ga,G*T1),'D1ga,GT':(D1*ga,G*T)}.items() for a in range(3) for e in range(3) for sg in (1,-1) if abs(gb)==abs(c**((b-2)*(q+1)+q)*D1**(b-2)*(c**a*u+sg*c**e*v))]
    print(q,'g0',c0,'| gb',cb,'| raw g0,gb,G0,Gb,D0,Db:',[(x>0)-(x<0) for x in (g0,gb,G0,Gb,dS(b*q,Wf)[0],dS(b*q+b-1,Wf)[0],dS(b*q,H)[1],dS(b*q+b-1,H)[1])],'| signs: G0/G^b-ish',(G0>0)-(G0<0),(Gb>0)-(Gb<0),'om=',(G*ga*T*D>0)-(G*ga*T*D<0))
