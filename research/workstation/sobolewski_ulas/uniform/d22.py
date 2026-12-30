from flint import fmpz_mat
def s(x):
    t=0
    while x: t+=x%3; x//=3
    return t
for k in (22,23):
    print(k,[ (n,int(fmpz_mat(n,n,[s(i+j+k) for i in range(n) for j in range(n)]).det())!=0) for n in range(14,20)])
