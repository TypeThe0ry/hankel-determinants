import sys, random; sys.path.insert(0,__import__('os').path.dirname(__import__('os').path.abspath(__file__)))
from lib import det, bord, cpow, Fr
from generic import sym, sub
random.seed(2)
res=[0,0]
for trial in range(300):
    c=random.choice([2,3,4,5]); kp=random.randint(2,7); p=random.randint(0,3)
    X=sym(p+1)
    def L(sizes):
        offs=[0]
        for s in sizes: offs.append(offs[-1]+s)
        N=offs[-1]; M=[[0]*N for _ in range(N)]
        for i in range(1,kp):
            for ii in range(1,kp):
                f=c*((i+ii==kp+1)-(i+ii==kp))
                for a in range(sizes[i-1]):
                    for bb in range(sizes[ii-1]): M[offs[i-1]+a][offs[ii-1]+bb]=f*X[a][bb]
        return M
    D=lambda q: det(sub(X,q,q)); S=lambda q: bord(sub(X,q,q)); G=det([r[:p]+[1] for r in X[:p+1]])
    M=L([p]*(kp-1)); dv=det(M); av=bord(M)
    ok = (D(p)==0 and dv==0) or cpow(Fr(dv,D(p)**(kp-1)),c) is not None
    if D(p)!=0: ok = ok and Fr(av,dv)==-Fr(kp*(kp-1),2*c)*Fr(S(p),D(p))
    res[0 if ok else 1]+=1
    if kp>=3:
        for sizes,f in (([p+1]*(kp-2)+[p], D(p+1)**(kp-3)*G**2),([p+1]+[p]*(kp-2), D(p)**(kp-3)*G**2)):
            M=L(sizes); dv=det(M); av=bord(M)
            ok = dv==0 and ((f==0 and av==0) or (f!=0 and cpow(Fr(av,f),c) is not None))
            res[0 if ok else 1]+=1
print(res)
