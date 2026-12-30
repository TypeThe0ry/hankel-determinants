import flint, random
from fractions import Fraction as Fr
def det(rows):
    n=len(rows)
    if n==0: return Fr(1)
    M=flint.fmpq_mat(n,n,[flint.fmpq(Fr(x).numerator,Fr(x).denominator) for r in rows for x in r]); return Fr(str(M.det()))
def T(H,n): # 1^T adj H 1 = -det [[H,1],[1,0]]
    if n==0: return Fr(0)
    return -det([[H(i,j) for j in range(n)]+[1] for i in range(n)]+[[1]*n+[0]])
random.seed(1)
for trial in range(6):
  K=random.randint(-5,5); c=random.choice([2,3,Fr(1,2),5]); m=3
  a=[random.randint(-9,9) for _ in range(40)]
  H=lambda i,j:a[i+j+m]; Wf=lambda i,j: Fr(a[i+j+m-1]+K-a[i+j+m])/c
  Wp=lambda i,j: Fr(a[i+j+m]+K-a[i+j+m+1])/c   # W^{(m)}
  out=[]
  for q in range(0,7):
    d=det([[Wf(i,j) for j in range(q)] for i in range(q)]); e=det([[Wf(i,j) for j in range(q+1)] for i in range(q+1)])
    Phi=d*T(H,q+1)+c*e*T(H,q)
    G=det([[Wf(i,j) for j in range(q)]+[1] for i in range(q+1)])
    Dm=det([[Wp(i,j) for j in range(q)] for i in range(q)])
    out.append(Phi/(c**q*G*Dm) if G*Dm!=0 else None)
  print(c,K,out)
