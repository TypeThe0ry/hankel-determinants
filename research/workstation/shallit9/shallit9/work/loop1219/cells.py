import sys; sys.path.insert(0,'.')
from h import *
a=seq(1<<12)
def v2(x):
    x=abs(int(x)); c=0
    if x==0: return 'ZERO'
    while x%2==0: x//=2; c+=1
    return c
for j in range(4,9):
    p=2**j; h=v2(hank(a,p,p).det()); base=h-(2*j-2)
    print('j',j,'p',p,'v2H_p(p)=',h,'base=h-(2j-2)=',base,'eps_L',a[p-1]-a[2*p-1],'a[3p..3p+3]-a[2p..2p+3]',[a[3*p+t]-a[2*p+t] for t in range(4)],'a[p-4..p-1]-a[2p-4..2p-1]',[a[p-t]-a[2*p-t] for t in range(4,0,-1)])
    for n in range(p-2,p+4):
        print('   n=p%+d'%(n-p),' '.join('k=p%+d:%s'%(k-p, (lambda v: v if isinstance(v,str) else v-base)(v2(hank(a,n,k).det()))) for k in range(p-5,p+6)))
    A=int(hank(a,p+1,p+1).det()); B=int(hank(a,p,p+1).det()); Cc=int(hank(a,p-1,p+1).det())
    print('   check H_{p+1}(p+1) = e*H_p(p+1) -+ H_{p-1}(p+1):', [ (e,sg) for e in (-3,-2,-1,1,2,3) for sg in (1,-1) if A==e*B+sg*Cc])
