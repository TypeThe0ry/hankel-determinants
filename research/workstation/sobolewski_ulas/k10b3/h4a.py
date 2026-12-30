exec(open('../note3/supplement/check_shift89_b3.py').read().split("# W3 formulas")[0])
F['H4']=lambda i,j:s(i+j+4); F['W3']=lambda i,j:w(i+j+4)
from flint import fmpz
def fac(x):
    x=int(x)
    if x==0: return '0'
    return str(fmpz(x).factor())
for n in range(0,40):
    h,T=DS('H4',n); g=bord('H4',n)
    u,r=divmod(n,3)
    print(n,r,'h',fac(h),'T',fac(T),'g',fac(g),' |', 'T1u',fac(DS('H1',u)[1]),'T2u',fac(DS('H2',u)[1]),'T2u1',fac(DS('H2',u+1)[1]),'D1',fac(DS('W1',u)[0]),'D1+',fac(DS('W1',u+1)[0]))
