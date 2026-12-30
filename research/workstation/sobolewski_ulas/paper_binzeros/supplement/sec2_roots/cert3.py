# Certificate search, invariant-disc variant (Lemma 6.2): rigorous Arb max/min; places with |t| within 1e-6 of 2 are skipped.
# Certify Schubr Conj 6.2 for the roots of one irreducible factor f, via backward search from state 0.
import sys, pickle, flint, functools
from flint import fmpq_poly, fmpq, arb, acb
flint.ctx.prec=256
RM=60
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
        if abs(az-2)<arb('1e-6'): continue   # place with |t| within 1e-6 of 2: not used (S need only be nonempty)
        mx=arb.max(az, arb(2)); mn=arb.min(az,arb(2))
        # rigorous: for l>RM, |t^-l gamma(l)| <= q^l / (2(1-rho^(RM+1))) with q = 1/|z| if |z|<2, q = 2/|z|^2 if |z|>2
        rho=mn/mx; q = (1/az) if az<2 else (arb(2)/az**2)
        tail = q**(RM+1)/(2*(1-rho**(RM+1))*(1-q))
        # invariant disc D(c,R): centre = (midpoint of) fixed point of sigma -> sigma/t + W_1
        c0=W[1]/(1-1/z); c=acb(c0.real.mid(),c0.imag.mid())
        cand=[abs(c/z**r+W[r]-c)/(1-az**(-r)) for r in range(1,RM+1)]
        cand.append((abs(W[RM]-c)+tail+abs(c)*az**(-(RM+1)))/(1-az**(-(RM+1))))
        cand.append(abs(c))
        R=functools.reduce(arb.max,cand)
        C=(c,R)
        data.append((z,az,W,tail,C))
    if not data: return 'near |t|=2'
    def ok(p):  # necessary condition: bounded at every expanding place (conservative)
        for z,az,W,tail,C in data:
            c,R=C
            v=abs(ev(p,z)-c)
            if v>R: return False   # arb comparison True only if certainly greater
        return True
    def large_r_excluded(s):
        for z,az,W,tail,C in data:
            d=abs(ev(s,z)-W[RM])-2*tail
            c,R=C
            if d>0 and d*az**(RM+1) > R+abs(c): return True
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
        print('ok',c,res['states'],flush=True)
        exp=tuple(reversed(c))
        fine= res['unresolved']==0 and not res['cycle'] and res['paths']==[exp]
        if fine: good+=1
        else: bad.append((c,res)); print('NOT CERTIFIED',c,res,flush=True)
    print('certified',good,'of',len(items)); print('bad',len(bad))
