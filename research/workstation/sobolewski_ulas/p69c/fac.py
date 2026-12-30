import flint,sys,sympy as sp
blk=sys.argv[1]; N=int(sys.argv[2])
def c(m):
    s=bin(m)[2:] if m else '0'
    return sum(1 for i in range(len(s)-len(blk)+1) if s[i:i+len(blk)]==blk)
seq=[c(m) for m in range(2*N+2)]
for n in range(1,N+1):
    dh=flint.fmpz_mat(n,n,[seq[i+j] for i in range(n) for j in range(n)]).det()
    print(n,sp.factorint(int(dh)) if dh else 0)
