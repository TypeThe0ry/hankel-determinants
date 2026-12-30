import random,sys
def sig(w):
    m={1:[1,2],2:[2,3],3:[1,4],4:[3,2]}; return [c for y in w for c in m[y]]
MOD=1<<200
def v2(x):
    if x%MOD==0: return 999
    return ((x&-x).bit_length()-1)
def smith_exps(M):
    M=[r[:] for r in M]; n=len(M); ex=[]
    for t in range(n):
        best=None
        for i in range(t,n):
            for j in range(t,n):
                e=v2(M[i][j]%MOD)
                if best is None or e<best[0]: best=(e,i,j)
        e,i,j=best
        if e>=999: ex+= [999]*(n-t); break
        M[t],M[i]=M[i],M[t]
        for r in M: r[t],r[j]=r[j],r[t]
        piv=M[t][t]; u=pow(piv>>e,-1,MOD)
        for i in range(t+1,n):
            if M[i][t]%MOD:
                f=((M[i][t]>>e)*u)%MOD
                M[i]=[(a-f*b)%MOD for a,b in zip(M[i],M[t])]
        for j in range(t+1,n):
            if M[t][j]%MOD:
                f=((M[t][j]>>e)*u)%MOD
                for r in M: r[j]=(r[j]-f*r[t])%MOD
        ex.append(e)
    return sorted([e for e in ex if e>0],reverse=True)
J=int(sys.argv[1]); w=[2]
for _ in range(J): w=sig(w)
p=1<<J
random.seed(1)
for trial in range(6):
    tau=[0,1,2,3,4] if trial==0 else [0]+[random.randrange(1,1<<30) for _ in range(4)]
    x=[tau[c] for c in w]
    S=[[x[(i+j)%p] for j in range(p)] for i in range(p)]
    E=smith_exps(S)
    ties=[r+1 for r in range(len(E)-1) if E[r]==E[r+1]]
    print('tau',tau[1:],'mod2',[t%2 for t in tau[1:]],'E',E,'ties at r',ties)
