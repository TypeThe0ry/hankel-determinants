import flint
def c(m,w='11'):
    s=bin(m)[2:]; return sum(1 for i in range(len(s)-len(w)+1) if s[i:i+len(w)]==w)
N=int(__import__('sys').argv[1])
cs=[c(s) for s in range(2*N)]
out=[]
for n in range(1,N+1):
    d=int(flint.fmpz_mat(n,n,[cs[i+j] for i in range(n) for j in range(n)]).det())
    if d==0: out.append((n,'Z')); continue
    v=0
    while d%2==0: d//=2; v+=1
    v3=0
    while d%3==0: d//=3; v3+=1
    out.append((n,v,v3))
print(out)
