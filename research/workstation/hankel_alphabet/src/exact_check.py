import sys
def lam_list(L):
    lam=[0]*L
    for k in range(L):
        lam[k]= (1 if (k//2)%2==0 else -1) if k%2==0 else lam[(k-1)//2]
    return lam
def slots(J):
    lam=lam_list(J//4+4); S=[]
    for j in range(J):
        r,pos=divmod(j,4); c=(0 if lam[r+1]==1 else 1) if r%2==0 else (2 if lam[r+1]==1 else 3); S.append(c*4+pos)
    return S
def bareiss_minors(a,N):
    # exact leading minors via direct Bareiss per n (with pivoting not needed: compute det of each n separately using fraction-free with row swaps)
    out=[]
    for n in range(1,N+1):
        M=[[a[r+c] for c in range(n)] for r in range(n)]
        sign=1; prev=1
        for k in range(n-1):
            if M[k][k]==0:
                sw=next((r for r in range(k+1,n) if M[r][k]!=0),None)
                if sw is None: det=0; break
                M[k],M[sw]=M[sw],M[k]; sign=-sign
            for i in range(k+1,n):
                for j in range(k+1,n):
                    M[i][j]=(M[i][j]*M[k][k]-M[i][k]*M[k][j])//prev
            prev=M[k][k]
        else:
            det=sign*M[n-1][n-1]
        out.append(det)
    return out
V=[169,169,117,32,323,271,326,326,169,169,271,323,323,271,117,23]
S=slots(200)
a=[V[s] for s in S]
I,N=40,20
for m,pi in [(9,0),(121,1),(9,1),(121,0)]:
    ze=zo=0
    for i in range(pi,I,2):
        for n,d in enumerate(bareiss_minors(a[i:],N),1):
            if d%m==0:
                if n%2==0: ze+=1
                else: zo+=1
    print(m,pi,ze,zo)
