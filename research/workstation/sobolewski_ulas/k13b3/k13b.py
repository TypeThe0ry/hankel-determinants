exec(open('k13a.py').read().split('bad=0')[0])
need=set()
for e in range(0,300):
    if inD(e):
        for n in range(max(1,e-13),e+3): need.add(n)
res={}
for n in sorted(need):
    if n>255: break
    q,rho=divmod(n,3)
    if rho==0: continue
    qq = q if rho==1 else q   # P5 at q for both
    d,S=DS('W4',q) if rho==1 else DS('W4',q+1)
    x=1+Q(S,2*d) if d else None
    P,Ph=P5(q,x if x is not None else 1)
    u,rp=divmod(q,3)
    cat=('D' if inD(u) else '')+('D-1' if inD(u+1) else '')+('D+1' if inD(u-1) else '')+('D-2' if inD(u+2) else '')
    val = (Q(P,Ph)-x) if (Ph and x is not None) else None
    print(n,rho,'q',q,'u',u,"rho'",rp,cat,'d0' if d==0 else '', 'Phi0' if Ph==0 else '', 'P0' if P==0 else '', float(val) if val is not None else None)
