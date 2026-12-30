# Certificate search for Section 6 (rigorous arb.max for M; change suggested by the second referee).
# Certify Schubr Conj 6.2 for the roots of one irreducible factor f, via backward search from state 0.
import sys, pickle, flint, functools
from flint import fmpq_poly, fmpq, arb, acb
flint.ctx.prec=256
RM=60

from flint import nmod_poly, fmpz_poly
NPREC=200
def unit_part(fz):
    """Hensel-lift f = g*u over Z/2^NPREC with g = x^m mod 2, u = (unit-root part) mod 2, u squarefree mod 2.
    Returns u (fmpz_poly, monic) or None if not applicable."""
    fb=nmod_poly([int(c) for c in fz.coeffs()],2)
    m=0
    while m<=fb.degree() and int(fb.coeffs()[m])==0: m+=1
    if m==0 or m>fb.degree(): return None
    h=nmod_poly([int(c) for c in fb.coeffs()[m:]],2)
    if h.degree()<1 or h.gcd(h.derivative()).degree()>0: return None
    g0=nmod_poly([0]*m+[1],2); u0=h
    G,S,T=g0.xgcd(u0)   # S*g0+T*u0=1
    assert G.degree()==0
    lift=lambda p: fmpz_poly([int(c) for c in p.coeffs()])
    g=lift(g0); u=lift(u0); M=2**NPREC
    for k in range(1,NPREC):
        E=fz-g*u
        cs=[int(c) for c in E.coeffs()]
        assert all(c%(2**k)==0 for c in cs)
        Eb=nmod_poly([ (c>>k)&1 for c in cs] or [0],2)
        dg=(Eb*T)%g0
        du=(Eb-dg*u0)//g0
        g=g+(2**k)*lift(dg); u=u+(2**k)*lift(du)
        g=fmpz_poly([c%M for c in g.coeffs()]); u=fmpz_poly([c%M for c in u.coeffs()])
    return u
def v2int(x):
    x=int(x)
    if x==0: return 10**9
    k=0
    while x%2==0: x//=2;k+=1
    return k
def integral_at_unit_primes(p,u):
    """True unless p is certainly non-integral at some prime above 2 dividing u (t a unit there)."""
    if p.is_zero(): return True
    d=int(p.denom()); k=v2int(d)
    if k==0: return True
    if k>=NPREC-5: return True
    A=fmpz_poly([int(c) for c in (p*d).coeffs()])
    R=A%u   # u monic, exact over Z
    return all(v2int(c)>=k for c in R.coeffs())
def run(fcoeffs, comp, maxstates=int(sys.argv[3]) if len(sys.argv)>3 else 20000, verbose=False):
    f=fmpq_poly(list(fcoeffs)); x=fmpq_poly([0,1])
    md=lambda a: a % f
    def inv(a):
        g,s,_=a.xgcd(f)   # s*a + _*f = g (constant)
        return md(s/g.coeffs()[0]) if g.degree()==0 else None
    tp=[fmpq_poly([1])]
    for r in range(1,RM+1): tp.append(md(tp[-1]*x))
    V=[None]; 
    for r in range(1,RM+1):
        d=tp[r]-2**r
        gam=md(fmpq(2**(r-1))*inv(d))
        V.append(gam if r==1 else md(x*V[-1]+gam))
    roots=[z for z,m in f.complex_roots()]
    ev=lambda a,z: sum((acb(c)*z**i for i,c in enumerate(a.coeffs())),acb(0))
    exp=[z for z in roots if abs(z)>1]
    if not exp: return 'no expanding place'
    data=[]
    for z in exp:
        az=abs(z)
        W=[None]+[ev(V[r],z)/z**r for r in range(1,RM+1)]
        # tail bound for |W_r - W_RM| and sup: sum_{l>RM} |z|^-l 2^(l-1)/||z|^l-2^l|
        mx=max(az, arb(2)); mn=min(az,arb(2))
        if abs(az-2)<arb('1e-6'): return 'near |t|=2'
        # rigorous: for l>RM, |t^-l gamma(l)| <= q^l / (2(1-rho^(RM+1))) with q = 1/|z| if |z|<2, q = 2/|z|^2 if |z|>2
        rho=mn/mx; q = (1/az) if az<2 else (arb(2)/az**2)
        tail = q**(RM+1)/(2*(1-rho**(RM+1))*(1-q))
        M=functools.reduce(arb.max,[abs(W[r]) for r in range(1,RM+1)])+tail
        C=M/(1-1/az)
        data.append((z,az,W,tail,C))
    fz=fmpz_poly([int(c) for c in f.coeffs()]); U2=unit_part(fz)
    def ok(p):  # necessary condition: bounded at every expanding place (conservative)
        if U2 is not None and not integral_at_unit_primes(p,U2): return False
        for z,az,W,tail,C in data:
            v=abs(ev(p,z))
            if v>C: return False   # arb comparison True only if certainly greater
        return True
    def large_r_excluded(s):
        for z,az,W,tail,C in data:
            d=abs(ev(s,z)-W[RM])-2*tail
            if d>0 and d*az**(RM+1) > C: return True
        return False
    zero=fmpq_poly([0])
    nodes={(): zero}; key=lambda a: tuple(a.coeffs())
    edges=[]  # (from_key (later state), r, to_key (earlier state))
    idx={key(zero):0}; states=[zero]; frontier=[0]; unresolved=0
    while frontier:
        nf=[]
        for i in frontier:
            s=states[i]
            if not large_r_excluded(s): unresolved+=1
            for r in range(1,RM+1):
                p=md(tp[r]*s-V[r])
                if not ok(p): continue
                k=key(p)
                if k not in idx:
                    idx[k]=len(states); states.append(p); nf.append(idx[k])
                    if len(states)>maxstates: return 'too many states'
                edges.append((i,r,idx[k]))
        frontier=nf
    # zero compositions = backward paths 0 -> ... -> 0
    adj={}
    for a,r,b in edges: adj.setdefault(a,[]).append((r,b))
    # nodes that can reach 0 (in backward-edge direction)
    rev={}
    for a,r,b in edges: rev.setdefault(b,[]).append(a)
    can=set([0]); st=[0]
    while st:
        u=st.pop()
        for a in rev.get(u,[]):
            if a not in can: can.add(a); st.append(a)
    # enumerate simple 0->0 paths; detect cycles among nonzero nodes in 'can'
    paths=[]; cyc=[False]
    def dfs(u,path,vis):
        for r,b in adj.get(u,[]):
            if b==0: paths.append(path+[r]); continue
            if b not in can: continue
            if b in vis: cyc[0]=True; continue
            if len(paths)>50: return
            dfs(b,path+[r],vis|{b})
    dfs(0,[],set())
    return dict(states=len(states),unresolved=unresolved,cycle=cyc[0],paths=[tuple(p) for p in paths])
if __name__=='__main__':
    m=pickle.load(open(sys.argv[1],'rb')); L=int(sys.argv[2])
    L0=int(sys.argv[4]) if len(sys.argv)>4 else 1
    items=[(k,v[0]) for k,v in m.items() if L0<=sum(v[0])<=L]
    items.sort(key=lambda kv:(sum(kv[1]),kv[1]))
    good=0; bad=[]
    for k,c in items:
        res=run(k,c)
        if isinstance(res,str): bad.append((c,res)); print(c,res,flush=True); continue
        print('ok',c,res['states'],'unitprune' ,flush=True)
        exp=tuple(reversed(c))
        fine= res['unresolved']==0 and not res['cycle'] and res['paths']==[exp]
        if fine: good+=1
        else: bad.append((c,res)); print('NOT CERTIFIED',c,res,flush=True)
    print('certified',good,'of',len(items)); print('bad',len(bad))
