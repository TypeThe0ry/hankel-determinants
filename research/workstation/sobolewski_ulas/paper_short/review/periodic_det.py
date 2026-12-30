from flint import nmod_mat, nmod_poly
import sympy as sp
def roots_mod(coeffs, p):  # coeffs high->low
    return [x for x in range(p) if sum(c*pow(x,len(coeffs)-1-i,p) for i,c in enumerate(coeffs))%p==0]
def find_prime(coeffs, start):
    p=start
    while True:
        p=sp.nextprime(p)
        r=roots_mod(coeffs,p) if p<10**5 else None
        if r: return p,r
def H(n,tv,p):
    K=max(1,(2*n).bit_length()+1)
    w=[pow(tv,j,p) for j in range(K)]
    s=[]
    for m in range(2*n):
        v=0;j=0;mm=m
        while mm:
            if mm&1: v+=w[j]
            mm>>=1;j+=1
        s.append(v%p)
    return int(nmod_mat(n,n,[s[i+j] for i in range(n) for j in range(n)],p).det())
fams={'t^2+t+2':([1,1,2],['110'*j for j in (1,2,3)]),
      'cubic':([1,3,2,2],['100'*j for j in (1,2,3)]),
      't^2+2t+2':([1,2,2],['1100'*j for j in (1,2)]+['1100'*j+'11' for j in (0,1,2)]+['11','1111','110011']),
      }
for name,(co,words) in fams.items():
    p,rs=find_prime(co,30000)
    for wd in words:
        n=int(wd,2)+1
        print(name,p,wd,n,[H(n,r,p) for r in rs], "control n+1:",H(n+1,rs[0],p))
