import flint, sys
def s3(z):
    r=0
    while z: r+=z%3; z//=3
    return r
def IH(k,n): return any(3**(l-1)+2<=n%3**l<=2*3**(l-1)-1 and 3**(l-1)+2<=(n+k)%3**l<=2*3**(l-1)-1 for l in range(1,12))
P1,P2=2**61-1,2**31-1
K,N=int(sys.argv[1]),int(sys.argv[2]); bad=0; tot=0
for k in range(0,K+1):
  seq=[s3(z) for z in range(2*N+k+2)]
  for n in range(1,N+1):
    if (n,k)==(1,0): continue
    M=flint.nmod_mat(n,n,[seq[i+j+k] for i in range(n) for j in range(n)],P1)
    z=int(M.det())==0
    if z and not IH(k,n):
      M2=flint.nmod_mat(n,n,[seq[i+j+k] for i in range(n) for j in range(n)],P2); z=int(M2.det())==0
    tot+=1
    if z!=IH(k,n):
      if z and IH(k,n)==False: bad+=1; print('BAD',k,n)
      elif not z and IH(k,n): bad+=1; print('BAD-vanish',k,n)
print('checked',tot,'bad',bad)
