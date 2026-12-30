exec(open('../note3/supplement/check_shift89_b3.py').read().split("# W3 formulas")[0])
def inG(m,l): r=m%3**l; return 3**(l-1)+2<=r<=3**l-3**(l-1)-1
def conj_zero(n,k): return any(inG(n,l) and inG(n+k,l) for l in range(1,14))
P=2**61-1
for k in (11,12,13):
    diff=[];bad=[]
    for n in range(1,300):
        A=nmod_mat(n,n,[s(i+j+k) for i in range(n) for j in range(n)],P)
        nz=A.det()!=0
        win=any(inD(e) for e in range(n-2,n+k+1))
        if nz!=(not conj_zero(n,k)): bad.append(n)
        if nz!=win: diff.append(n)
    print(k,'conj fails',bad,'window differs',diff)
