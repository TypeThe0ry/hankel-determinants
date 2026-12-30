import sys; sys.path.insert(0,'.')
from h import *
from flint import fmpq_mat, fmpq
a=seq(1<<12)
print('a[1:3]=',a[1:3],' H_11(189) for a+2:',hank([x+2 for x in a],11,189).det())
for j in (4,5,7):
    p=2**j; u=a[p:2*p]; lam=sum(u)
    S=fmpq_mat(p,p,[u[(x+y)%p] for x in range(p) for y in range(p)]); Si=S.inv()
    t=2
    S2=fmpq_mat(p,p,[u[(x+y)%p]+t for x in range(p) for y in range(p)]); S2i=S2.inv()
    c=fmpq(-t,lam*(lam+t*p))
    print('j',j,'lam',lam,'Sherman-Morrison (S+tJ)^-1 = S^-1 + c J, c=',c,':',all(S2i[x,y]==Si[x,y]+c for x in range(p) for y in range(p)))
    if j==7:
        g=[Si[0,m] for m in range(p)]
        r=117; s=61
        # find which cyclic offset matches for t=0: H_{p-r}(p+s)=±detS det(g_{c0+i+j})
        H0=hank(a,p-r,p+s).det(); dS=S.det()
        for c0 in range(p):
            G=fmpq_mat(r,r,[g[(c0+x+y)%p] for x in range(r) for y in range(r)])
            D=G.det()
            if abs(D*dS)==abs(H0):
                Gi=G.inv(); K=sum(Gi[x,y] for x in range(r) for y in range(r))  # S_r(g)/H_r(g)
                print(' offset',c0,'H_r(g)=nonzero', D!=0,' dual kernel 1^T G^-1 1 =',K,' dual root -1/K =',-1/K if K!=0 else None)
                for tt in (-6,-4,-3,-2,-1,1,2,3,4):
                    cc=fmpq(-tt,lam*(lam+tt*p))
                    print('   t=%d c(t)=%s  1+c(t)K = %s'%(tt,cc,1+cc*K))
                break
