import flint
def c(m,w='11'):
    s=bin(m)[2:]; return sum(1 for i in range(len(s)-len(w)+1) if s[i:i+len(w)]==w)
N=600
cs=[c(s) for s in range(2*N)]
for p in (2,3,5,7):
    z=[n for n in range(1,N+1) if flint.nmod_mat(n,n,[cs[i+j] for i in range(n) for j in range(n)],p).det()==0]
    print(p,len(z),z[:40])
