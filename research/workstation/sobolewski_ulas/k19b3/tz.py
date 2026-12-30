import flint,sys
def s3(n):
    t=0
    while n: t+=n%3; n//=3
    return t
def inD(m):
    if m<0: return False
    while m:
        if m%3==1: return False
        m//=3
    return True
p=2**61-1; N=int(sys.argv[1]); K=int(sys.argv[2])
S=[s3(i) for i in range(2*N+K+2)]
for k in range(1,K):
    bad=[]
    best=None
    Tz={}
    for n in range(1,N):
        A=[S[i+j+k] for i in range(n) for j in range(n)]
        h=flint.nmod_mat(n,n,A,p).det(); h1=flint.nmod_mat(n,n,[a+1 for a in A],p).det()
        Tz[n]=(int(h1-h)!=0)
    # find window [n-a,n+b] best matching
    res=[]
    for a in range(0,4):
        for b in range(0,k+3):
            mism=[n for n in range(1,N) if Tz[n]!=any(inD(m) for m in range(n-a,n+b+1))]
            res.append((len(mism),a,b,mism[:6]))
    res.sort(); print(k,res[0])
