from flint import fmpz_mat, fmpq_mat, fmpz
def c(m):
    k=0
    while m: k+=(m%3==2); m//=3
    return k
def d(m): return c(m+1)-c(m)
def det(f,n,c0=0): return fmpz_mat(n,n,[f(i+j)+c0 for i in range(n) for j in range(n)]).det() if n else fmpz(1)
def info(f,n):
    a=det(f,n); b=det(f,n,1); return int(a), int(b-a)   # det, 1^T adj 1
def fac(x):
    if x==0: return '0'
    s='-' if x<0 else ''
    return s+'.'.join(f'{p}^{e}' if e>1 else f'{p}' for p,e in fmpz(abs(x)).factor()) if abs(x)>1 else s+'1'
if __name__=='__main__':
    for n in range(1,46):
        h,S=info(c,n); dd,t=info(d,n)
        print(n,'| H',fac(h),'| S_H',fac(S),'| D',fac(dd),'| S_D',fac(t))
