import sys
N=int(sys.argv[1]); P=int(sys.argv[2])
K=98*N+400; L=K+2*N+4
a=[1]
sub={1:(1,2),2:(2,3),3:(1,4),4:(3,2)}
while len(a)<L+8:
    b=[]
    for x in a: b+=list(sub[x])
    a=b
a=a[:L]
prev=a[:]; inv_pp=[1]*L; invA=[pow(x,P-2,P) for x in prev]
rl=L
def exact_det(M):  # fractions-free check: Bareiss on small matrices
    n=len(M); M=[r[:] for r in M]; sign=1; prevp=1
    for i in range(n-1):
        if M[i][i]==0:
            for j in range(i+1,n):
                if M[j][i]!=0: M[i],M[j]=M[j],M[i]; sign=-sign; break
            else: return 0
        for j in range(i+1,n):
            for k in range(i+1,n):
                M[j][k]=(M[j][k]*M[i][i]-M[j][i]*M[i][k])//prevp
        prevp=M[i][i]
    return sign*M[n-1][n-1]
inv=inv_pp
for n in range(1,8):
    nl=rl-2
    cur=[ (prev[k]*prev[k+2]-prev[k+1]**2)*inv[k+2] % P for k in range(nl)]
    print("n=%d digest=%d"%(n+1,sum(cur)%(1<<64)))
    # direct determinant check of H_{n+1}(0..2)
    for k in (0,1,5):
        M=[[ (a[k+i+j]) for j in range(n+1)] for i in range(n+1)]
        assert exact_det(M)%P==cur[k], ("det mismatch",n+1,k)
    invC=[pow(c,P-2,P) for c in cur]
    pp=prev; prev=cur; inv=invA; invA=invC; rl=nl
print("direct determinant checks passed")
