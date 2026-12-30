# Independent numeric check of r321's block-triangular identity (s=1, B=b).
import sys, random, itertools
sys.path.insert(0,'.')
from h import seq
P=(1<<61)-1
a=seq(1<<16)
def sig(w):
    m={1:[1,2],2:[2,3],3:[1,4],4:[3,2]}; return [c for y in w for c in m[y]]
def pmul(f,g):
    r=[0]*(len(f)+len(g)-1)
    for i,x in enumerate(f):
        if x:
            for j,y in enumerate(g): r[i+j]=(r[i+j]+x*y)%P
    return r
def padd(f,g,cf=1):
    n=max(len(f),len(g)); f=f+[0]*(n-len(f)); g=g+[0]*(n-len(g)); return [(x+cf*y)%P for x,y in zip(f,g)]
def solve_mod(Mx,rhs):  # square, mod P
    n=len(Mx); A=[row[:]+[rhs[i]] for i,row in enumerate(Mx)]
    for c in range(n):
        piv=next(r for r in range(c,n) if A[r][c]%P)
        A[c],A[piv]=A[piv],A[c]; inv=pow(A[c][c],P-2,P)
        A[c]=[x*inv%P for x in A[c]]
        for r in range(n):
            if r!=c and A[r][c]:
                f=A[r][c]; A[r]=[(x-f*y)%P for x,y in zip(A[r],A[c])]
    return [A[i][n] for i in range(n)]
def det_mod(Mx):
    n=len(Mx); A=[r[:] for r in Mx]; d=1
    for c in range(n):
        piv=next((r for r in range(c,n) if A[r][c]%P),None)
        if piv is None: return 0
        if piv!=c: A[c],A[piv]=A[piv],A[c]; d=-d
        d=d*A[c][c]%P; inv=pow(A[c][c],P-2,P)
        for r in range(c+1,n):
            f=A[r][c]*inv%P
            if f: A[r]=[(x-f*y)%P for x,y in zip(A[r],A[c])]
    return d%P
def run(b,e,Ts,sB=1):
    B=b*sB
    j=B.bit_length()-1
    g={}
    for i in (1,2,3,4):
        w=[i]
        for _ in range(j): w=sig(w)
        g[i]=list(reversed(w))
    D=padd(g[2],g[1],-1); N=padd(padd(g[3],g[1],-1),D,-2); M=padd(padd(g[4],g[1],-1),D,-3)
    V={'D':D,'N':N,'M':M}
    def mono(ex):  # ex=(dD,dN,dM)
        f=[1]
        for k,c in zip('DNM',ex):
            for _ in range(c): f=pmul(f,V[k])
        return f
    E_ex=sorted([ex for ex in itertools.product(range(e+1),repeat=3) if sum(ex)==e],key=lambda x:(x[0],x[1]))
    R_ex=sorted([ex for ex in itertools.product(range(e),repeat=3) if sum(ex)==e-1],key=lambda x:(x[0],x[1]))
    mon={ex:mono(ex) for ex in E_ex}; vj={ex:mono(ex) for ex in R_ex}
    L=len(E_ex)
    def lam_at(F,z0):  # lambda_b evaluated at Z=z0
        return sum(F[q*b+b-1]*pow(z0,q,P) for q in range((len(F))//b+1) if q*b+b-1<len(F))%P
    # choose row-index set I (x^i, i<b) giving nonzero minor at a random point
    z=12345
    Lam=lambda z0:[[lam_at(pmul([0]*i+[1],mon[ex]),z0) for ex in E_ex] for i in range(b)]
    LL=Lam(z)
    I=[]
    for i in range(b):
        cand=I+[i]
        sub=[LL[t] for t in cand]
        # rank check via det of Gram-like: greedy using rank of rows
        import flint
        if flint.nmod_mat(len(cand),L,[x for r in sub for x in r],P).rank()==len(cand): I=cand
        if len(I)==L: break
    assert len(I)==L
    degA=L*(e*sB+1)+2; npts=degA+2
    pts=list(range(2,2+npts))
    # for each target i0 (dual to D*v_i0), coefficients c_t(z0)*d0(z0)
    def dual_vals(z0):
        LZ=Lam(z0); Ms=[[LZ[t][l] for t in I] for l in range(L)]  # Ms[l][t]
        d0=det_mod(Ms)
        sols={}
        for ex in R_ex:
            tgt=(ex[0]+1,ex[1],ex[2]); l0=E_ex.index(tgt)
            rhs=[0]*L; rhs[l0]=d0
            sols[ex]=solve_mod(Ms,rhs)
        return d0,sols
    vals=[dual_vals(z0) for z0 in pts]
    def interp(ys):  # Lagrange -> coefficient list
        n=len(pts); coef=[0]*n
        for i,xi in enumerate(pts):
            num=[1]; den=1
            for jx,xj in enumerate(pts):
                if jx!=i: num=pmul(num,[(-xj)%P,1]); den=den*(xi-xj)%P
            f=ys[i]*pow(den,P-2,P)%P
            coef=padd(coef,[c*f%P for c in num])
        while len(coef)>1 and coef[-1]==0: coef.pop()
        return coef
    delta=interp([v[0] for v in vals])
    U={}
    for ex in R_ex:
        u=[0]
        for ti,t in enumerate(I):
            cz=interp([v[1][ex][ti] for v in vals])
            poly=[0]*(len(cz)*b)
            for q,c in enumerate(cz): poly[q*b+t]=c
            u=padd(u,poly)
        U[ex]=u
    # check pairing tables at a random z (sanity of duality)
    na,nc=2,2
    maxbad=0; checked=0
    def mu_s(poly):  # poly in t -> poly in Z
        out=[0]*(len(poly)//sB+2)
        for m,c in enumerate(poly):
            if m%sB==sB-1: out[(m-sB+1)//sB]=(out[(m-sB+1)//sB]+c)%P
        return out
    def tpow(al):  # t^al as x-poly
        return [0]*(b*al)+[1]
    for T in Ts:
        k=B*T
        for exi in R_ex:
            for exj in R_ex:
                rel=None
                if exi==exj: rel='diag'
                elif (exj[0]-1,exj[1]+1,exj[2])==exi: rel='N'
                elif (exj[0]-1,exj[1],exj[2]+1)==exi: rel='M'
                for al in range(sB):
                    for be in range(sB):
                        pz0=mu_s(pmul([0]*(al+be)+[1],delta))
                        for A_ in range(na):
                            for C in range(nc):
                                F=pmul(pmul(pmul(U[exi],tpow(al)),pmul(vj[exj],tpow(be))),[0]*(B*(A_+C))+[P-1]+[0]*(B-1)+[1])
                                lhs=sum(F[m]*a[k+m] for m in range(len(F)))%P
                                pz=pmul([0]*(A_+C)+[P-1,1],pz0)
                                def w(x):
                                    if rel=='diag': return x
                                    if rel=='N': return 1 if x==3 else 0
                                    if rel=='M': return 1 if x==4 else 0
                                    return 0
                                rhs=sum(c*w(a[T+l]) for l,c in enumerate(pz))%P
                                checked+=1
                                if lhs!=rhs: maxbad+=1
    return L,len(R_ex),checked,maxbad
for b,e,Ts,sB in ((16,2,[1,7,333],2),(16,3,[2,50],2),(8,2,[3,40],4)):
    r=run(b,e,Ts,sB); print('b',b,'s',sB,'e',e,'L',r[0],'r',r[1],'entries checked / mismatches:',r[2],r[3],flush=True)
