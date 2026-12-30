from flint import fmpq_mat
import sys
for b in (5,6,7,8):
    c=b-1
    def s(m):
        t=0
        while m>0: t+=m%b; m//=b
        return t
    def inD(n):
        if n<0: return False
        while n:
            if n%b not in (0,b-1): return False
            n//=b
        return True
    H=lambda N: fmpq_mat(N,N,[s(i+j+1) for i in range(N) for j in range(N)])
    for q in range(1,40):
        for (M,N,lab) in ((b*q,b*q+2,'bq+2'),(b*q,b*q-2,'bq-2')):
            if lab=='bq+2' and not inD(b*q): continue
            if lab=='bq-2' and not inD(b*q-1): continue
            if max(M,N)>150: continue
            if lab=='bq+2':
                HM=H(M); GM=HM.inv(); HN=H(N)
                C=fmpq_mat(M,2,[s(i+M+1+l) for i in range(M) for l in range(2)])
                Dm=fmpq_mat(2,2,[s(M+k+M+1+l) for k in range(2) for l in range(2)])
                S=Dm-C.transpose()*GM*C
                print(b,lab,q,'S=',[str(S[0,0]),str(S[0,1]),str(S[1,1])],'detS sign',(S.det()>0)-(S.det()<0))
            else:
                # border from N=bq-2 up to M=bq: S is Schur of H_N in H_M
                HN=H(N); GN=HN.inv()
                C=fmpq_mat(N,2,[s(i+N+1+l) for i in range(N) for l in range(2)])
                Dm=fmpq_mat(2,2,[s(N+k+N+1+l) for k in range(2) for l in range(2)])
                S=Dm-C.transpose()*GN*C
                print(b,lab,q,'S=',[str(S[0,0]),str(S[0,1]),str(S[1,1])],'detS sign',(S.det()>0)-(S.det()<0))
    sys.stdout.flush()
