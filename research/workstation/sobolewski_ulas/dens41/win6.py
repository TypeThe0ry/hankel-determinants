from fractions import Fraction as F
f1=lambda x:(2*x**3-2*x+1)/(x**4+9*x**2-2*x-9); f2=lambda x:(2*x-1)/(x**2+4*x+10)
gA=lambda x:-(x**4-2*x**2+2*x+1)/((x-2)*(x**2-x+1)*(x**2+3*x+3))   # rho=0,1 increment (x=x_q)
gB=lambda x:x/(3*x**2+1)          # rho=2 (x_q), rho=5 (x_{q+1})
gC=lambda x:-1/(x-4)              # rho=3 (x_q), rho=4 (x_{q+1})
# digit e of m: rho=e+1 (q=m') for e<=4, rho=0 (q=m'+1) for e=5; state (u,v)=(x_{m'},x_{m'+1})
I={0:lambda u,v:gA(u),1:lambda u,v:gB(u),2:lambda u,v:gC(u),3:lambda u,v:gC(v),4:lambda u,v:gB(v),5:lambda u,v:gA(v)}
T={0:lambda u,v:(u/6,f1(u)),1:lambda u,v:(f1(u),f2(u)),2:lambda u,v:(f2(u),F(1,6)),3:lambda u,v:(F(1,6),f2(v)),4:lambda u,v:(f2(v),f1(v)),5:lambda u,v:(f1(v),v/6)}
c=T[3](*T[2](F(-1,5),F(1,7))); print('reset state',c, T[3](*T[2](F(1,9),F(-2,7))))
def tot(e):
    s=c; t=0
    for d in (e,2,3): t+=I[d](*s); s=T[d](*s)
    return t,s
for e in range(6): print(e,tot(e))
