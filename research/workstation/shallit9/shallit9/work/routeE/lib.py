import random, itertools, sys
P=(1<<61)-1
MORPH={1:(1,2),2:(2,3),3:(1,4),4:(3,2)}
def useq(N):
    w=[1]
    while len(w)<N: w=[c for x in w for c in MORPH[x]]
    return w[:N]
U=useq(1<<14)
F=(1,2,1,3); G=(2,3,4,2)   # f,g: first/last letters (checked below)
for c in (1,2,3,4): assert MORPH[c]==(F[c-1],G[c-1])
for m in range(2000): assert U[2*m]==F[U[m]-1] and U[2*m+1]==G[U[m]-1]
def det(M):
    n=len(M); M=[r[:] for r in M]; d=1
    for c in range(n):
        p=None
        for r in range(c,n):
            if M[r][c]%P: p=r;break
        if p is None: return 0
        if p!=c: M[c],M[p]=M[p],M[c]; d=-d
        d=d*M[c][c]%P; inv=pow(M[c][c],P-2,P)
        for r in range(c+1,n):
            f=M[r][c]*inv%P
            if f:
                Mr=M[r];Mc=M[c]
                for j in range(c,n): Mr[j]=(Mr[j]-f*Mc[j])%P
    return d%P
def H(w,m,k):
    """det(w[u_{k+i+j}]) w is tuple of 4 weights indexed by letter-1"""
    if m==0: return 1
    return det([[w[U[k+i+j]-1] for j in range(m)] for i in range(m)])
def comp(psi,m):  # psi o m  (m = F or G tuple)
    return tuple(psi[m[c]-1] for c in range(4))
def rnd(): return tuple(random.randrange(1,P) for _ in range(4))
def nullspace(rows, ncols):
    """rows: list of lists mod P (samples x features). return basis of {c: rows.c=0}"""
    M=[r[:] for r in rows]; piv=[]; r=0
    for c in range(ncols):
        p=None
        for i in range(r,len(M)):
            if M[i][c]%P: p=i;break
        if p is None: continue
        M[r],M[p]=M[p],M[r]
        inv=pow(M[r][c],P-2,P); M[r]=[x*inv%P for x in M[r]]
        for i in range(len(M)):
            if i!=r and M[i][c]:
                f=M[i][c]; Mi=M[i]; Mr=M[r]
                M[i]=[(a-f*b)%P for a,b in zip(Mi,Mr)]
        piv.append(c); r+=1
        if r==len(M): break
    free=[c for c in range(ncols) if c not in piv]
    basis=[]
    for fcol in free:
        v=[0]*ncols; v[fcol]=1
        for i,pc in enumerate(piv): v[pc]=(-M[i][fcol])%P
        basis.append(v)
    return basis
def ratrec(a,B=10**6):
    # rational reconstruction of a mod P
    r0,r1=P,a%P; s0,s1=0,1
    while r1>B:
        q=r0//r1; r0,r1=r1,r0-q*r1; s0,s1=s1,s0-q*s1
    if s1<0: s1,r1=-s1,-r1
    return (r1,s1)
