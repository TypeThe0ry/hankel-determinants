exec(open('k8.py').read().split('# W3 formulas')[0])
from flint import nmod_mat
def inG(m,l): r=m%3**l; return 3**(l-1)+2<=r<=3**l-3**(l-1)-1
def conj_zero(n,k): return any(inG(n,l) and inG(n+k,l) for l in range(1,14))
def Dm(a,b_): return any(inD(e) for e in range(a,b_+1))
def pred9(n):
    p,r=divmod(n,3)
    if r<2: return Dm(p-1,p+3)
    q,rr=divmod(p,3)
    return rr!=1 and (inD(q) or inD(q+1))
for n in range(1,3000):
    assert pred9(n)==(not conj_zero(n,9)),n
print('pred9 == conjecture n<3000')
for n in range(0,150):
    q,r=divmod(n,3); g=bord('W3',n)
    if r==0: f=bord('W1',q)*DS('W1',q)[0]**2
    elif r==1: f=0
    else: f=bord('W1',q)*DS('W1',q+1)[0]**2
    assert abs(g)==abs(f),n
print('G3 ok')
pr=2**61-1
for n in range(1,400):
    d=nmod_mat(n,n,[s(i+j+9) for i in range(n) for j in range(n)],pr).det()
    assert (int(d)!=0)==pred9(n),n
print('k=9 n<400 ok')
