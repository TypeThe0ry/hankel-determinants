# Conjecture 4.7 test via closed form: log|H(n,1)|
import math, sys
sys.path.insert(0,'.')
def loglev(n):
    N=n-1; K=N.bit_length()-1; b=[(N>>i)&1 for i in range(K+1)]
    r=0; nk=n; lg=0.0; R=0.0
    for k in range(K,-1,-1):
        r = r+1 if (k<K and b[k]==b[k+1]) else 1
        lu=math.log((2**r-1))-(r-1)*math.log(2)
        if k==0 or b[k-1]==b[k]:
            E=2**k; lg+=(2*nk-3*2**k-1)*math.log(2)+E*lu; nk-=2**k
        else:
            E=2*nk-2**(k+1)-1; lg+=E*lu; nk=2**(k+1)-nk+1
        R+=2**(r-1)/(2**r-1)
    return lg+math.log(R)
KMAX=int(sys.argv[1])
L=[None,None]+[loglev(n) for n in range(2,2**(KMAX+1)+3)]
viol1=[];viol2=[]
for k in range(0,KMAX):
    nk=-(-2**(k+2)//3); top=2**(k+1)+1; nk1=-(-2**(k+3)//3)
    for n in range(nk,top):
        if not L[n+1]>L[n]+1e-12: viol1.append((k,n))
    for n in range(top,nk1):
        if not L[n+1]<L[n]-1e-12: viol2.append((k,n))
print('4.7(1) violations:',len(viol1),viol1[:10]); print('4.7(2) violations:',len(viol2),viol2[:10])
