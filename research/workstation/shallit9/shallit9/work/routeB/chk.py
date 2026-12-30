import sys
M={1:(1,2),2:(2,3),3:(1,4),4:(3,2)}
def u(i):
    s=1
    for b in bin(i)[2:]: s=M[s][int(b)] if False else s
    return s
# build by substitution
sig={1:[1,2],2:[2,3],3:[1,4],4:[3,2]}
a=[1]
while len(a)<200000: a=[y for x in a for y in sig[x]]
# note sigma(1)=12: fixed point
def det_mod(Mx,p):
    n=len(Mx);Mx=[r[:] for r in Mx];d=1
    for c in range(n):
        pr=next((r for r in range(c,n) if Mx[r][c]%p),None)
        if pr is None:return 0
        Mx[c],Mx[pr]=Mx[pr],Mx[c]
        inv=pow(Mx[c][c],-1,p)
        for r in range(c+1,n):
            f=Mx[r][c]*inv%p
            if f:Mx[r]=[(x-f*y)%p for x,y in zip(Mx[r],Mx[c])]
    return 1
n=int(sys.argv[1]);seen={}
for k in range(0,20000):
    w=tuple(a[k:k+2*n-1])
    if w not in seen:seen[w]=k
print(len(seen))
for p in (2,3,5,7,11,13):
    print(p,sum(1 for w in seen if det_mod([[w[i+j] for j in range(n)] for i in range(n)],p)==0))
