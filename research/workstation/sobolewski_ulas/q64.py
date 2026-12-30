# Q6.4: P_n(t)=sum_k 2^(r_k-1) t^k prod_{i!=k}(t^{r_i}-2^{r_i}) is monic in Z[t].
from flint import fmpz_poly
from roots import rk
t=fmpz_poly([0,1]); bad=[]
for n in range(2,2049):
    r=rk(n); K=len(r)-1
    full=fmpz_poly([1])
    for i in range(K+1): full*= (t**r[i]-2**r[i])
    P=fmpz_poly([0])
    for k in range(K+1):
        P+= 2**(r[k]-1)*t**k*(full//(t**r[k]-2**r[k]))
    if P.coeffs()[-1]!=1 or P.degree()!=K-1+sum(r): bad.append(n)
print('non-monic or wrong degree n<=2048:',bad)
