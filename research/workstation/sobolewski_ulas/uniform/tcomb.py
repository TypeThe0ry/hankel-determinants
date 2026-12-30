exec(open('zcomb.py').read().split('N=int')[0])
def ZT(k,n): return n>0 and any(3**(l-1)+1<=n%3**l<=2*3**(l-1) and 3**(l-1)+1<=(n+k)%3**l<=2*3**(l-1) for l in range(1,16))
def Tfac(k,n):
    j,tau=divmod(k,3); q,rho=divmod(n,3)
    if tau==0: return {0:[('D',j,q),('T',j,q)],1:[('D',j,q),('T',j,q+1)],2:'zero'}[rho]
    if tau==1: return {0:[('D',j,q),('T',j+1,q)],1:[('D',j,q),('G',j,q),('D',j+1,q)],2:[('D',j,q+1),('G',j,q),('D',j+1,q)]}[rho]
    return {0:[('D',j+1,q),('D',j,q),('T',j+1,q)],1:[('D',j+1,q),('G',j,q)],2:[('D',j+1,q),('D',j,q+1),('T',j+1,q+1)]}[rho]
Z2=lambda f: ZT(f[1],f[2]) if f[0]=='T' else Z(f)
import sys
N=int(sys.argv[1]); bad=0
for k in range(1,N):
  for n in range(1,N):
    fs=Tfac(k,n); z=True if fs=='zero' else any(Z2(f) for f in fs)
    if z!=ZT(k,n):
      bad+=1
      if bad<10: print(k,n,z,ZT(k,n),fs)
print('bad',bad)
