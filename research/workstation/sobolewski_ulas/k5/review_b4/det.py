from flint import fmpz_mat
import sys
b=4; NMAX=int(sys.argv[1])
def s(m):
    r=0
    while m: r+=m%b; m//=b
    return r
def inD(m):
    if m<0: return False
    while m:
        if m%b not in (0,b-1): return False
        m//=b
    return True
def Hz(k,n): return fmpz_mat(n,n,[s(i+j+k) for i in range(n) for j in range(n)])
def sgn(x): return (x>0)-(x<0)
dets5={}; bad=0
for n in range(1,NMAX+1):
    d5=Hz(5,n).det(); dets5[n]=d5
    pred_nz=any(inD(m) for m in range(n-2,n+6))
    if (d5!=0)!=pred_nz: print('VANISH MISMATCH',n); bad+=1
    if any(inD(n+t) for t in range(4)) and n>=2:
        d1=Hz(1,n+2).det()
        same = sgn(d5)==sgn(d1)
        pred = (n%4==0) or (n%16 in (2,10,13,15))
        if same!=pred: print('SIGN MISMATCH',n,same,pred); bad+=1
# coranks
for n in range(1,NMAX+1):
    r=Hz(5,n).rank(); cor=n-r
    nz=[m for m in range(0,NMAX+1) if (m==0 or dets5[m]!=0)]
    dist=min(abs(n-m) for m in nz)
    if any(dets5[m]!=0 for m in range(n,NMAX+1)) and cor!=dist: print('CORANK MISMATCH',n,cor,dist); bad+=1
print('done bad=',bad, 'det1=',dets5[1])
