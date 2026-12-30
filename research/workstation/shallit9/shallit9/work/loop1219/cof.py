import sys; sys.path.insert(0,'.')
from h import *
a=seq(1<<12)
def v2(x):
    x=abs(int(x)); c=0
    if x==0: return None
    while x%2==0: x//=2; c+=1
    return c
for j in range(3,10):
    p=2**j; eps=a[p-1]-a[2*p-1]
    h=v2(hank(a,p,p).det())
    row=[v2(hank(a,p-1,p+s).det()) for s in range(4)]
    print(j,p,'v2 H_p(p)',h,'predicted',h-(2*j-2),'| v2 H_{p-1}(p+s), s=0..3:',row,'| v2 H_{p+2}(p):',v2(hank(a,p+2,p).det()),'| eps',eps,'v2 H_{p+2}(p-3):',v2(hank(a,p+2,p-3).det()),'pred',h-(2*j-2)+(3 if eps==2 else 0))
