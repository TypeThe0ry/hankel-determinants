from flint import fmpz_mat, fmpz
def sd(n,b):
    s=0
    while n: s+=n%b; n//=b
    return s
def H(n,b,k=0): return int(fmpz_mat(n,n,[sd(i+j+k,b) for i in range(n) for j in range(n)]).det())
def fac(v):
    if v==0: return '0'
    return ('-' if v<0 else '')+'*'.join(f'{p}^{e}' if e>1 else str(p) for p,e in fmpz(abs(v)).factor()) if abs(v)>1 else str(v)
print('binary, shift k=1: n, det'); print([ (n,fac(H(n,2,1))) for n in range(1,34)])
print('binary, shift k=2:'); print([ (n,fac(H(n,2,2))) for n in range(1,34)])
print('base 3, k=0:'); print([ (n,fac(H(n,3))) for n in range(1,41)])
print('base 4, k=0:'); print([ (n,fac(H(n,4))) for n in range(1,34)])
