import sympy as sp
k,P,lam,d,a=sp.symbols('kappa P lambda delta a',positive=True)
# entries of Q_M from (QM): eps*k1*t=-lam, eps*t^2=lam^2/Delta=-lam^2/delta
ekt=-lam; et2=-lam**2/d
psiM=k*P+ekt; psipM=k*P
chiM=k**2*P+2*k*ekt+et2; iotaM=k**2*P+k*ekt; chipM=k**2*P
mM=sp.simplify(chiM*chipM-iotaM**2)
print('mbar_M =',sp.factor(mM), ' text claims', sp.factor(-k**2*lam**2*(P+d)/(P*d)))
# cross-check with neigh5: eps*phi_N'*kappa^2*t^2, phi_N'=P+delta
print('neigh5 value', sp.factor(et2*(P+d)*k**2))
D2=-a-psiM; D3=a-psipM
mN=mM-(D2**2*chipM-2*D2*D3*iotaM+D3**2*chiM)/P
L=sp.symbols('L',positive=True)
claim=a*k**2/d*(a*L**2*P+4*a*d*(L-1)-2*k*L**2*P*(P+d))
diff=sp.simplify(mN-claim.subs(L,lam/(k*P)))
print('mN5b difference:',diff)
# q=0 case
b=sp.symbols('b',positive=True); c=b-1
kk=1/c; PP=2/b; et=-1/c
D3v=1-kk*PP; D2v=D3v-2
mq0=et*kk**2*PP-kk**2*(D2v-D3v)**2-et*D3v**2/PP
print('q=0:',sp.simplify(mq0-(1/c)*(b/2-6/c)))
# also check q=0 directly from (mN5) generic with lam=0? lam=0 -> k1=0; use eps t^2=-1/c directly
e=sp.expand(mN*d*P)
print('degree in kappa of mbar_N (lambda fixed):', sp.degree(e,k), sp.Poly(e,k).all_coeffs()[:2])
