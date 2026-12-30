# Data for Remark 2.3 of the note (exact integer arithmetic). c(m) = number of digits 1 of m in base b.
#  b=4: relations between (delta,tau) at orders 4q+1, 4q+2, 4q+3 and at orders q, q+1; orders n with det[c(i+j)]_n = 0.
#        signs of det[c(i+j)]_n / 1^T adj([c(i+j)]_n) 1 for 2<=n<=60.
#  b=5: orders n with det[c(i+j)]_n = 0.
from flint import fmpz_mat
def cnt(b,a):
    def c(m):
        t=0
        while m: t+=(m%b==a); m//=b
        return t
    return c
def dt(c,q):
    if q==0: return (1,0)
    M=fmpz_mat(q,q,[c(i+j+1)-c(i+j) for i in range(q) for j in range(q)]); D=int(M.det())
    return D,int((M+fmpz_mat(q,q,[1]*(q*q))).det())-D
c=cnt(4,1); QM=28
T=[dt(c,q) for q in range(4*QM+4)]
bad=[]
for q in range(QM+1):
    for n,(x,y) in ((4*q+1,T[q]),(4*q+3,T[q+1])):
        d,t=T[n]
        if d*(x*x+4*x*y-2*y*y)!=t*(x*x+y*y) or (d,t)==(0,0): bad.append(n)
    d,t=T[4*q+2]
    if t!=-3*d or d>=0: bad.append(4*q+2)
print('b=4 a=1: failures of the relations of Remark 2.3 for q<=%d:'%QM,bad)
for b,NM in ((4,120),(5,150)):
    c=cnt(b,1)
    print('b=%d a=1: orders n<=%d with det[c(i+j)]_n = 0:'%(b,NM),[n for n in range(1,NM+1) if fmpz_mat(n,n,[c(i+j) for i in range(n) for j in range(n)]).det()==0])
c=cnt(4,1); pos=neg=0
for n in range(2,61):
    M=fmpz_mat(n,n,[c(i+j) for i in range(n) for j in range(n)]); D=int(M.det()); S=int((M+fmpz_mat(n,n,[1]*(n*n))).det())-D
    if D*S>0: pos+=1
    if D*S<0: neg+=1
print('b=4 a=1: ratio det/(1^T adj 1), 2<=n<=60: positive for %d orders, negative for %d orders'%(pos,neg))
