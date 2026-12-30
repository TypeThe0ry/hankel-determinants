exec(open('k16a.py').read().split('bad=0')[0])
import sys
K=int(sys.argv[1])
need=set()
for e in range(0,300):
    if inD(e):
        for n in range(max(1,e-K),e+3): need.add(n)
for n in sorted(need):
    if n>230: break
    q,rho=divmod(n,3)
    if K==16 and rho==0: continue
    if K==17 and rho!=1: continue
    if K==16:
        d,S=DS('W5',q) if rho==1 else DS('W5',q+1); x=1+Q(S,2*d) if d else None; mu=2
    else:
        d,S=DS('W6',q); x=2+Q(S,2*d) if d else None; mu=1
    P,Ph=P6(q,x if x is not None else 2,mu)
    u,rp=divmod(q,3)
    cat=('D' if inD(u) else '')+('D-1' if inD(u+1) else '')+('D+1' if inD(u-1) else '')+('D-2' if inD(u+2) else '')
    val=(Q(P,Ph)-x) if (Ph and x is not None) else None
    print(n,rho,'q',q,'u',u,"rp",rp,cat,'d0' if d==0 else '','Phi0' if Ph==0 else '','P0' if P==0 else '', float(val) if val is not None else None)
