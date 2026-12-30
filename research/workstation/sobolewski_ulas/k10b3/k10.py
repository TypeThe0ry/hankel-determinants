exec(open('../note3/supplement/check_shift89_b3.py').read().split("# W3 formulas")[0])
F['H4']=lambda i,j:s(i+j+4)
from flint import nmod_mat
def inG(m,l): r=m%3**l; return 3**(l-1)+2<=r<=3**l-3**(l-1)-1
def conj_zero(n,k): return any(inG(n,l) and inG(n+k,l) for l in range(1,14))
def P4(q,x,mu=2):
    d,S=DS('W3',q); e,eS=DS('W3',q+1); G=bord('W3',q)
    hA,TA=DS('H4',q+1); hB,TB=DS('H4',q); gm=bord('H4',q)
    P=d*hA+c*e*hB+((x+2*mu-3)*d-q_(mu*mu*S,c))*TA+c*((x+2*mu-3)*e-q_(mu*mu*eS,c))*TB-2*mu*G*gm
    return P, d*TA+c*e*TB
bad=0
for n in range(1,100):
    A=fmpz_mat(n,n,[s(i+j+10) for i in range(n) for j in range(n)]); h=int(A.det())
    q,r=divmod(n,3)
    if r==0:
        d,S=DS('W3',q); hh,TT=DS('H4',q); f=d*(4*d*hh+TT*(8*d-6*S))
    elif r==1:
        d,S=DS('W3',q); P,Phi=P4(q,1); f=d*P+q_(S,2)*Phi
    else:
        d,S=DS('W3',q+1); P,Phi=P4(q,1); f=d*P+q_(S,2)*Phi
    if (h==0)!=(f==0) or (h and not up2(h,f)): bad+=1; print('red10 mismatch',n)
print('red10 checked, bad',bad)
for q in range(0,120):
    for rho in (1,2):
        n=3*q+rho
        if conj_zero(n,10): continue
        dd=DS('W3',q if rho==1 else q+1)[0]
        x=1+sig('W3',q if rho==1 else q+1)/2 if dd else None
        if not dd: print('D3 factor zero at needed n',n); continue
        P,Phi=P4(q,x)
        print(n,q,q%3,'P/Phi=%s'%(float(q_(P,Phi)) if Phi else ('Phi0 P'+('nz' if P else 'ZERO'))))
