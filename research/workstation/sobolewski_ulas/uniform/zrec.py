# verify product formulas for G^{(t)}_n and D-zero recursion; check interval rules satisfy recursion
import flint, sys
def nu3(z):
    v=0
    while z%3==0: z//=3; v+=1
    return v
w=lambda z:1+nu3(z)
def Wm(t,r,s_): return flint.fmpz_mat(r,s_,[w(i+j+t+1) for i in range(r) for j in range(s_)])
def D(t,n): return 1 if n==0 else Wm(t,n,n).det()
def G(t,n):
    M=flint.fmpz_mat(n+1,n+1,[ (w(i+j+t+1) if j<n else 1) for i in range(n+1) for j in range(n+1)])
    return M.det()
def Gpred(t,n):
    s,tau=divmod(t,3); q,rho=divmod(n,3)
    if tau==0: return [None,('G',s,q),('D',s,q),('D',s,q)] if rho==0 else ([0] if rho==1 else [('G',s,q),('D',s,q+1),('D',s,q+1)])
    if tau==1: return [('G',s,q),('D',s,q),('D',s+1,q)] if rho==0 else ([('G',s,q),('D',s,q+1),('D',s+1,q)] if rho==1 else [('G',s+1,q),('D',s,q+1),('D',s,q+1)])
    return [('G',s,q),('D',s+1,q),('D',s+1,q)] if rho==0 else ([('G',s+1,q),('D',s+1,q),('D',s,q+1)] if rho==1 else [('G',s+1,q),('D',s+1,q+1),('D',s,q+1)])
def Dpred(t,n):  # factors whose vanishing <=> D=0
    s,tau=divmod(t,3); q,rho=divmod(n,3)
    tab={(0,0):[('D',s,q)],(0,1):[('G',s,q),('D',s,q)],(0,2):[('G',s,q),('D',s,q+1)],
         (1,0):[('D',s,q),('D',s+1,q)],(1,1):[('G',s,q),('D',s+1,q)],(1,2):[('D',s,q+1),('D',s+1,q)],
         (2,0):[('D',s,q),('D',s+1,q)],(2,1):[('D',s,q+1),('D',s+1,q)],(2,2):[('G',s+1,q),('D',s,q+1)]}
    return tab[(tau,rho)]
val=lambda f: (D if f[0]=='D' else G)(f[1],f[2])
bad=0
TMAX=int(sys.argv[1]); NMAX=int(sys.argv[2])
for t in range(TMAX):
  for n in range(1,NMAX):
    g=G(t,n); fs=[f for f in Gpred(t,n) if f is not None]
    if fs==[0]: ok = g==0
    else:
      p=1
      for f in fs: p*=val(f)
      ok = abs(g)==abs(p)
    d=D(t,n); zd = any(val(f)==0 for f in Dpred(t,n))
    if not ok or (d==0)!=zd: bad+=1; print('BAD',t,n,g,d)
print('done bad',bad)
