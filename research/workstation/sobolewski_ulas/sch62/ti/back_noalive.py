import sys
sys.path.insert(0,'..')
from fractions import Fraction as F
exec(open('../gi.py').read().split('t=G(-1,1)')[0])
t=G(-1,1)
RM=int(sys.argv[1]) if len(sys.argv)>1 else 60
Vs={}; Ws={}
for r in range(1,RM+1):
    Vs[r]=V(r) if False else None
# compute V_r efficiently: V_r = t*V_{r-1} + gamma(r)
gam=lambda l: G(2**(l-1))/(t**l-G(2**l))
Vs[1]=gam(1)
for r in range(2,RM+1): Vs[r]=t*Vs[r-1]+gam(r)
tp={0:G(1)}
for r in range(1,RM+1): tp[r]=tp[r-1]*t
for r in range(1,RM+1): Ws[r]=Vs[r]/tp[r]
cx=lambda z: complex(float(z.a),float(z.b))
MW=max(abs(cx(Ws[r])) for r in Ws)
C=MW/(1-2**-0.5)
print('MW',MW,'C',C, 'W_inf~',cx(Ws[RM]))
def alive(z):
    return True
    if z.iszero(): return True
    return v2(z.norm())>=-1
start=[]
for r in range(1,RM+1):
    if r==2: continue
    s=G(0)-Vs[r]
    if abs(cx(s))<=C+1e-9 and alive(s): start.append((s,(r,)))
seen={}
frontier=start
for s,w in start: seen[(s.a,s.b)]=w
depth=0; found=None
while frontier and depth<40:
    depth+=1; nf=[]
    for s,w in frontier:
        for r in range(1,RM+1):
            p=tp[r]*s-Vs[r]
            if abs(cx(p))>C+1e-9 or not alive(p): continue
            if p.iszero(): found=w+(r,); break
            k=(p.a,p.b)
            if k not in seen: seen[k]=w+(r,); nf.append((p,w+(r,)))
        if found: break
    print('depth',depth,'frontier',len(nf),'seen',len(seen),flush=True)
    if found: print('FOUND zero path (top-down runs)',found); break
    frontier=nf
print('end; found' if found else 'closed without reaching 0' if not frontier else 'depth limit')
