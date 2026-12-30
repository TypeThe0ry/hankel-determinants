import numpy as np
V=[169,169,117,32,323,271,326,326,169,169,271,323,323,271,117,23]
def lam_arr(L):
    lam=np.zeros(L,dtype=np.int8)
    for k in range(L):
        lam[k]= (1 if (k//2)%2==0 else -1) if k%2==0 else lam[(k-1)//2]
    return lam
def A_arr(J):
    lam=lam_arr(J//4+8); A=np.zeros(J,dtype=np.int64)
    for j in range(J):
        r,pos=divmod(j,4)
        c=(0 if lam[r+1]==1 else 1) if r%2==0 else (2 if lam[r+1]==1 else 3)
        A[j]=V[c*4+pos]
    return A
class GF:
    """F_{p^2}=F_p[i], i^2=-1 (p=3 mod 4). element a+bi coded a+p*b"""
    def __init__(s,p):
        s.p=p; q=p*p; s.q=q
        a=np.arange(q)%p; b=np.arange(q)//p
        s.add=((a[:,None]+a[None,:])%p + p*((b[:,None]+b[None,:])%p)).astype(np.int16)
        s.sub=((a[:,None]-a[None,:])%p + p*((b[:,None]-b[None,:])%p)).astype(np.int16)
        re=(a[:,None]*a[None,:]-b[:,None]*b[None,:])%p; im=(a[:,None]*b[None,:]+b[:,None]*a[None,:])%p
        s.mul=(re+p*im).astype(np.int16)
        s.inv=np.zeros(q,dtype=np.int16)
        for x in range(1,q):
            s.inv[x]=int(np.where(s.mul[x]==1)[0][0])
    def wall(s,seq,R):
        """rows 0..R-1, row n has len(seq)-2(n-1) entries (n>=1). returns list of rows; raises on zero"""
        K=len(seq); rows=[np.ones(K+2,dtype=np.int16), np.array(seq,dtype=np.int16)]
        for n in range(1,R-1):
            r=rows[n]; rm=rows[n-1]
            num=s.sub[s.mul[r[:-2],r[2:]], s.mul[r[1:-1],r[1:-1]]]
            den=rm[2:len(r)]
            if (den==0).any(): raise ValueError("zero in row %d"%(n-1))
            rows.append(s.mul[num, s.inv[den]])
        return rows
