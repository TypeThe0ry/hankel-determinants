import flint,sys
blk=sys.argv[1]; N=int(sys.argv[2])
def c(m):
    s=bin(m)[2:] if m else '0'
    return sum(1 for i in range(len(s)-len(blk)+1) if s[i:i+len(blk)]==blk)
seq=[c(m) for m in range(2*N+2)]
out=[]
for n in range(1,N+1):
    H=flint.fmpq_mat(n,n,[seq[i+j] for i in range(n) for j in range(n)])
    dh=H.det()
    B=flint.fmpq_mat(n+1,n+1,[ (seq[i+j] if i<n and j<n else (0 if i==n and j==n else 1)) for i in range(n+1) for j in range(n+1)])
    S=-B.det()
    out.append((n,float(dh/S) if S!=0 else None, dh==0, S==0))
neg=[o[0] for o in out if o[1] is not None and o[1]<0]; zS=[o[0] for o in out if o[3]]
print(blk,'theta<0 at',len(neg),neg[:30]); print('S=0 at',zS[:30]); print('zeros',[o[0] for o in out if o[2]])
print('min positive theta', min((o[1],o[0]) for o in out if o[1] and o[1]>0))
