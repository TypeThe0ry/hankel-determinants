from defs import *
def detmod(M,p):
    M=[[x%p for x in r] for r in M]; n=len(M); d=1
    for c in range(n):
        piv=next((r for r in range(c,n) if M[r][c]),None)
        if piv is None: return 0
        if piv!=c: M[c],M[piv]=M[piv],M[c]; d=-d
        d=d*M[c][c]%p; iv=pow(M[c][c],p-2,p)
        for r in range(c+1,n):
            f=M[r][c]*iv%p
            if f: M[r]=[(x-f*y)%p for x,y in zip(M[r],M[c])]
    return d%p
J=4096; A=A_arr(J).tolist()
for p,par,name in [(3,1,'S3'),(11,0,'S11')]:
    F=GF(p)
    if p==3: seq=[((-1)**l*A[2*l+2])%3 for l in range(600)]
    else:    seq=[(3*(-1)**l*A[2*l+1])%11 for l in range(600)]
    s=[x+p*1 for x in seq]  # f+i
    W=F.wall(s,14)
    bad=0;tot=0
    for m in range(1,12):
        for sh in range(0,60):
            i=2*sh+par
            d=detmod([[A[i+r+c] for c in range(2*m)] for r in range(2*m)],p)
            w=int(W[m][sh]); a,b=w%p,w//p; N=(a*a+b*b)%p
            tot+=1
            dd=d*pow(9,m,p)%p if p==11 else d
            if not (dd==N or dd==(-N)%p): bad+=1
    print(name,"checked",tot,"mismatch(det != ±Norm W)",bad)
