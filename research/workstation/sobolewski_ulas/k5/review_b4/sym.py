import sympy as sp
k,P,d,l,a,g=sp.symbols('kappa P delta lam a gamma')
# entries of Q_M (Q_N = phi_N w w^T + g e3e3^T, phi_N=P+d), eps k1 t = -lam, eps t^2 = -lam^2/d
chi=k**2*P-2*k*l-l**2/d; io=k**2*P-k*l; chip=k**2*P+g
psi=k*P-l; psip=k*P
mM=chi*chip-io**2
print('mM check', sp.simplify(mM-(k**2*P*g-k**2*(P+d)*l**2/d-2*g*k*l-g*l**2/d)))
D2=-a-psi; D3=a-psip
mN=mM-(D2**2*chip-2*D2*D3*io+D3**2*chi)/P
L=l/(k*P)
m0=a*k**2/d*(a*L**2*P+4*a*d*(L-1)-2*k*L**2*P*(P+d))
print('decomp', sp.simplify(mN-(m0+g*(chi-D2**2/P))))
# delta*mM for gamma<0
print('neigh', sp.simplify(d*mM-((-g-k**2*(P+d))*l**2+(-g)*k*d*(2*l-k*P))))
