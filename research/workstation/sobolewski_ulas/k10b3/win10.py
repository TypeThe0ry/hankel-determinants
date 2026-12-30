exec(open('../note3/supplement/check_shift89_b3.py').read().split("# W3 formulas")[0])
def inG(m,l): r=m%3**l; return 3**(l-1)+2<=r<=3**l-3**(l-1)-1
def conj_zero(n,k): return any(inG(n,l) and inG(n+k,l) for l in range(1,14))
P=2**61-1
diff=[]
for n in range(1,400):
    A=nmod_mat(n,n,[s(i+j+10) for i in range(n) for j in range(n)],P)
    nz=A.det()!=0
    win=any(inD(e) for e in range(n-2,n+11))
    if nz!=(not conj_zero(n,10)): print('CONJ FAIL',n)
    if nz!=win: diff.append(n)
print('window differs at',diff)
