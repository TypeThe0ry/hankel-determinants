import sys, random; sys.path.insert(0,__import__('os').path.dirname(__import__('os').path.abspath(__file__)))
from lib import det, bord, cpow, Fr
random.seed(1)
def sym(N,lo=-3,hi=4):
    M=[[0]*N for _ in range(N)]
    for i in range(N):
        for j in range(i,N): M[i][j]=M[j][i]=random.randint(lo,hi)
    return M
def sub(M,r,s): return [row[:s] for row in M[:r]]
def MA(b,mu,sizes,X,Hj,x):
    c=b-1; offs=[0]
    for s in sizes: offs.append(offs[-1]+s)
    N=offs[-1]; M=[[0]*N for _ in range(N)]
    for r in range(mu+1):
        for u in range(mu+1):
            for i in range(sizes[r]):
                for jj in range(sizes[u]):
                    if r==0 and u==0: v=Hj[i][jj]+x
                    elif r==0: v=1-c*(u==mu)*X[i][jj]
                    elif u==0: v=1-c*(r==mu)*X[i][jj]
                    else: v=c*((r+u==mu+1)-(r+u==mu))*X[i][jj]
                    M[offs[r]+i][offs[u]+jj]=v
    return M
def stuff(b,q,X,Y):
    c=b-1
    D=lambda p: det(sub(X,p,p)); S=lambda p: bord(sub(X,p,p))
    G=det([r[:q]+[1] for r in X[:q+1]])
    h=lambda p: det(sub(Y,p,p)); T=lambda p: bord(sub(Y,p,p))
    gam=det([r[:q]+[1] for r in Y[:q+1]])
    return D,S,G,h,T,gam
res={}
for trial in range(400):
    b=random.choice([3,4,5,6,7]); c=b-1
    mu=random.randint(1,b-1); q=random.randint(0,3)
    N=q+2
    X=sym(N); Y=sym(N)
    Hj=[[Y[i][j]-b+c*X[i][j] for j in range(N)] for i in range(N)]
    D,S,G,h,T,gam=stuff(b,q,X,Y)
    Phi=D(q)*T(q+1)+c*D(q+1)*T(q)
    def P(x): return D(q)*h(q+1)+c*D(q+1)*h(q)+((x+2*mu-b)*D(q)-Fr(mu*mu,c)*S(q))*T(q+1)+c*((x+2*mu-b)*D(q+1)-Fr(mu*mu,c)*S(q+1))*T(q)-2*mu*G*gam
    def rec(name,ok): res.setdefault(name,[0,0]); res[name][0 if ok else 1]+=1
    def cmp(name,vals,fs):
        # vals,fs lists for x=0,1 ; check common ±c^e
        es=set()
        for v,f in zip(vals,fs):
            if f==0: 
                if v!=0: rec(name,False); return
                continue
            e=cpow(Fr(v)/Fr(f),c)
            if e is None: rec(name,False); print(name,b,mu,q,v,f); return
            es.add(e)
        rec(name,len(es)<=1)
    # P0
    for p in (q,q+1):
        sz=[p]*(mu+1)
        vals=[det(MA(b,mu,sz,X,Hj,x)) for x in (0,1)]
        if D(p)!=0:
            sg=Fr(S(p),D(p))
            fs=[D(p)**mu*(h(p)+(x+2*mu-b-Fr(mu*(mu+1),2*c)*sg)*T(p)) for x in (0,1)]
            cmp('P0',vals+[vals[1]-vals[0]],fs+[D(p)**mu*T(p)])
        else:
            fs=[D(p)**(mu-1)*(D(p)*h(p)+((x+2*mu-b)*D(p)-Fr(mu*(mu+1),2*c)*S(p))*T(p)) for x in (0,1)]
            cmp('P0-poly',vals,fs)
    # P1
    sz=[q+1]+[q]*mu
    vals=[det(MA(b,mu,sz,X,Hj,x)) for x in (0,1)]
    if D(q)!=0:
        vs=Fr(mu*(mu-1),2*c)*Fr(S(q),D(q))
        cmp('P1',vals+[vals[1]-vals[0]],[D(q)**(mu-1)*P(x+vs) for x in (0,1)]+[D(q)**(mu-1)*Phi])
    sz=[q+1]*mu+[q]
    vals=[det(MA(b,mu,sz,X,Hj,x)) for x in (0,1)]
    if D(q+1)!=0:
        vs=Fr(mu*(mu-1),2*c)*Fr(S(q+1),D(q+1))
        cmp('P2',vals+[vals[1]-vals[0]],[D(q+1)**(mu-1)*P(x+vs) for x in (0,1)]+[D(q+1)**(mu-1)*Phi])
    if mu>=3:
        for pp in (q,q+1):
            sz=[q+1,q+1]+[pp]*(mu-3)+[q,q]
            vals=[det(MA(b,mu,sz,X,Hj,x)) for x in (0,1)]
            f=D(pp)**(mu-3)*G**2*Phi
            nm='mid' if (G!=0 and D(pp)!=0) else 'mid-hypfail'
            cmp(nm,vals,[f,f])
print(res)
