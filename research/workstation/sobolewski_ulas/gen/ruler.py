from flint import fmpz_mat
def nu(m,b=2):
    c=0
    while m%b==0: m//=b;c+=1
    return c
def bc(m): return bin(m).count('1')
def b11(m): return bin(m&(m>>1)).count('1')
seqs={'nu2(m+1)':lambda m:nu(m+1),'1+nu2(m+1)':lambda m:1+nu(m+1),'nu2(m+2)':lambda m:nu(m+2),'e11(m) (#11 blocks)':b11,'e11(m+1)':lambda m:b11(m+1)}
for name,f in seqs.items():
    dets=[int(fmpz_mat(n,n,[f(i+j) for i in range(n) for j in range(n)]).det()) for n in range(1,70)]
    print(name,'zeros n<70:',[n+1 for n,d in enumerate(dets) if d==0]); print('   first dets:',dets[:16])
