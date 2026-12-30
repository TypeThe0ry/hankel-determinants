import flint
def nu(m,b):
    v=0
    while m%b==0: m//=b; v+=1
    return v
def w(m,b): return 1+nu(m,b)
def sb(m,b):
    s=0
    while m: s+=m%b; m//=b
    return s
def det(rows):
    n=len(rows)
    if n==0: return 1
    return int(flint.fmpz_mat(n,n,[x for r in rows for x in r]).det())
def Wm(t,r,s,b): return [[w(i+j+t+1,b) for j in range(s)] for i in range(r)]
def Hm(k,r,s,b): return [[sb(i+j+k,b) for j in range(s)] for i in range(r)]
def adjsum(M):
    # 1^T adj(M) 1 = -det [[M,1],[1^T,0]]
    n=len(M)
    if n==0: return 0
    B=[row+[1] for row in M]+[[1]*n+[0]]
    return -det(B)
def D(t,n,b): return det(Wm(t,n,n,b))
def S(t,n,b): return adjsum(Wm(t,n,n,b))
def G(t,n,b): return det([row+[1] for row in Wm(t,n+1,n,b)])
def h(k,n,b): return det(Hm(k,n,n,b))
def T(k,n,b): return adjsum(Hm(k,n,n,b))
def gam(k,n,b): return det([row+[1] for row in Hm(k,n+1,n,b)])
def inI(x,l,b,X):
    L=b**(l-1); c=b-1; r=x%(b**l)
    lo,hi={'D':(L+1,c*L-1),'G':(L,c*L-1),'T':(L+1,c*L),'H':(L+2,c*L-1)}[X]
    return lo<=r<=hi
def XY(X,Y,a,a2,b):
    if a==0: return False
    l=1
    while b**(l-1)<=max(a,a2)+1:
        if inI(a,l,b,X) and inI(a2,l,b,Y): return True
        l+=1
    return False
