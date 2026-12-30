# Numerical test of the defect variant: template (b,e) with L > b (or planted dependence), filters chosen along the D-degree filtration.
import sys, itertools
sys.path.insert(0,'/data/projects/math/shallit9/shallit9/work/loop1219')
from h import seq
from flint import nmod_poly, nmod_mat
P=(1<<61)-1
a=seq(1<<17)
def sig(w):
    m={1:[1,2],2:[2,3],3:[1,4],4:[3,2]}; return [c for y in w for c in m[y]]
def NP(c): return nmod_poly(c,P)
def run(b,e,Ts,nc,plant=False):
    j=b.bit_length()-1; g={}
    for i in (1,2,3,4):
        w=[i]
        for _ in range(j): w=sig(w)
        g[i]=NP(list(reversed(w)))
    D=g[2]-g[1]; N=g[3]-g[1]-2*D; M=g[4]-g[1]-3*D
    if plant: M=N   # planted extra dependence
    V={'D':D,'N':N,'M':M}
    def mono(ex):
        f=NP([1])
        for k,c in zip('DNM',ex):
            for _ in range(c): f=f*V[k]
        return f
    Eex=sorted([x for x in itertools.product(range(e+1),repeat=3) if sum(x)==e],key=lambda x:x[0])
    Rex=sorted([x for x in itertools.product(range(e),repeat=3) if sum(x)==e-1],key=lambda x:x[0])
    mon={x:mono(x) for x in Eex}; vj={x:mono(x) for x in Rex}
    # lambda_b over E=Q(Z): coefficient vector of F mod (x^b - Z) at x^{b-1}, as poly in Z; evaluate at Z=z0
    def red(F,z0):  # F mod x^b - z0 -> list of b coeffs
        c=[int(t) for t in F.coeffs()]; r=[0]*b
        for i,t in enumerate(c): r[i%b]=(r[i%b]+t*pow(z0,i//b,P))%P
        return r
    def vecs(z0): return {x:red(mon[x],z0) for x in Eex}
    # choose basis greedily by D-degree (at generic z), record I
    z=987654321; vv=vecs(z)
    basis=[]; I=[]; level0=[]
    def rk(lst): return nmod_mat(len(lst),b,[t for r in lst for t in r],P).rank() if lst else 0
    for d in range(e+1):
        for x in [x for x in Eex if x[0]==d]:
            if rk(basis+[vv[x]])>len(basis):
                basis.append(vv[x])
                if d==0: level0.append(x)
                else: I.append((x[0]-1,x[1],x[2]))   # x = D * v, v=(d-1,..)
    rho=len(basis); Bex=level0+[(v[0]+1,v[1],v[2]) for v in I]
    # dual functionals: u with lambda(u*m)= [m == target] for m in basis.  lambda(u*m) = sum_{p+q = b-1 mod b...}: use matrix of multiplication pairing
    # represent u by b coefficients; lambda(u*m) at Z=z0 = sum_i u_i * coeff_{x^{b-1}}(x^i m mod x^b - z0)
    def pairmat(z0):
        rows=[]
        for x in Bex:
            m=red(mon[x],z0); row=[]
            for i in range(b):
                # coefficient of x^{b-1} in x^i*m mod (x^b - z0)
                k=(b-1-i)%b; t=m[k]; 
                if b-1-i<0: t=t*pow(z0,P-2,P)%P   # never happens (i<b)
                row.append(t if i+k==b-1 else t*z0%P)
            rows.append(row)
        return rows
    # pick b-coordinate subset making rho x rho minor invertible, solve at many z, interpolate numerators * det
    import random
    PM=pairmat(z); cols=[]
    for i in range(b):
        sub=[[r[c] for c in cols+[i]] for r in PM]
        if nmod_mat(rho,len(cols)+1,[t for r in sub for t in r],P).rank()==len(cols)+1: cols.append(i)
        if len(cols)==rho: break
    npts=rho*(e+2)+5
    pts=list(range(3,3+npts))
    def solve_at(z0):
        PMz=pairmat(z0); Mz=nmod_mat(rho,rho,[PMz[r][c] for r in range(rho) for c in cols],P)
        dt=int(Mz.det()); inv=Mz.inv()
        sols={}
        for v in I:
            tgt=Bex.index((v[0]+1,v[1],v[2]))
            sols[v]=[int(inv[c,tgt])*dt%P for c in range(rho)]
        return dt,sols
    vals=[solve_at(z0) for z0 in pts]
    def interp(ys):
        return NP(list(nmod_poly.interpolate([NP([p]) for p in pts] if False else None) if False else []))
    def lag(ys):
        # Lagrange interpolation over F_P
        n=len(pts); res=NP([0])
        for i,xi in enumerate(pts):
            num=NP([1]); den=1
            for k,xk in enumerate(pts):
                if k!=i: num=num*NP([(-xk)%P,1]); den=den*(xi-xk)%P
            res=res+num*(ys[i]*pow(den,P-2,P)%P)
        return res
    U={}
    for v in I:
        u=NP([0])
        for ci,c in enumerate(cols):
            cz=[int(t) for t in lag([vv_[1][v][ci] for vv_ in vals]).coeffs()]
            poly=[0]*(len(cz)*b+1)
            for q,t in enumerate(cz): poly[q*b+c]=t
            u=u+NP(poly)
        U[v]=u
    if not I: return dict(L=len(Eex),rank=rho,dimV0=len(level0),I=0)
    degU=max(U[v].degree() for v in I)
    na=nc+ (degU//b) + e + 3
    out=[]
    for T in Ts:
        k=b*T
        rows=[U[v]*NP([0]*(b*A_)+[1]) for v in I for A_ in range(na)]
        colsF=[vj[v]*NP([0]*(b*C)+[P-1]+[0]*(b-1)+[1]) for v in I for C in range(nc)]
        n=max(max(r.degree() for r in rows),max(c.degree() for c in colsF))+1
        Mx=[]
        for r in rows:
            rc=[int(t) for t in r.coeffs()]
            row=[]
            for c in colsF:
                cc=[int(t) for t in c.coeffs()]
                # Lambda_k(r*c) = r^T K c
                f=(r*c); fc=[int(t) for t in f.coeffs()]
                row.append(sum(fc[m]*a[k+m] for m in range(len(fc)))%P)
            Mx.append(row)
        R=nmod_mat(len(rows),len(colsF),[t for r_ in Mx for t in r_],P).rank()
        out.append((T,R,len(I)*nc))
    return dict(L=len(Eex),rank=rho,dimV0=len(level0),I=len(I),rt=len(Rex),out=out)
for b,e,plant in ((32,7,False),):
    print(b,e,'plant' if plant else '',run(b,e,[1,5,37,200],4,plant),flush=True)
