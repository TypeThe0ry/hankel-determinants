import flint,sys
blk=sys.argv[1]; N=int(sys.argv[2])
def c(m):
    s=bin(m)[2:] if m else '0'
    return sum(1 for i in range(len(s)-len(blk)+1) if s[i:i+len(blk)]==blk)
d=[c(m+1)-c(m) for m in range(2*N+2)]
for q in range(1,N+1):
    D=flint.fmpq_mat(q,q,[d[i+j] for i in range(q) for j in range(q)])
    dl=D.det()
    if dl==0: print(q,'delta=0'); continue
    Di=D.inv(); one=[1]*q; p=[i%2 for i in range(q)]
    def f(u,v): return sum(u[i]*Di[i,j]*v[j] for i in range(q) for j in range(q) if u[i] and v[j])
    a,bb,g=f(one,one),f(one,p),f(p,p)
    print(q,int(dl) if abs(dl)<10**6 else ('+' if dl>0 else '-'),float(a),float(bb),float(g))
