# General shift k, nonvanishing half — exploration 12-23

Rule for b > k (checked exactly: b=10, k=5..9, n<125; b=12, k=6,8,10, n<160; genk2.py):
  det H^(k)_n != 0  iff  some e in D lies in [n-2, n+k]  and  n mod b not in [b+3-k, b-2].
Orders to prove nonzero, per e in D: e-k, e-k+1, e-k+2 and e-1 (if allowed), e, e+1, e+2.
Proposition two already gives e-k and e+2 (all k).  Remaining: e-k+1, e-k+2, e-1, e, e+1.
Obstacle: for k=2r+1 the Jacobi route uses the r x r leading minor of (H^(1)_{n+r})^{-1}; at the near-end
orders n ~ e the matrix H^(1)_{n+r} is singular once r>=3, and at N=bq the Gram matrix Q_N on (1,e_0..e_{r-1})
has rank one, so all minors of size >=2 vanish there and at N+-1 those of size >=3 vanish (these are the
extra singular orders, consistent with the rule) — the nonzero orders need another base matrix.
Tried: (1) sign-propagation through the Hankel Desnanot-Jacobi identity across k (djtab.py, b=5):
   only 106 of 303 targets follow from signs alone -> not sufficient.
(2) Pade-table square-block theorem: predicted zeros are unions of squares G_l x G_l in (n, n+k-1);
   frames of these squares do NOT cover the orders near D (frame.py: many uncovered), so block theory
   alone does not finish; it could give the far-end orders from one nonzero witness per square.
Next idea: odd/even k via H^(j)_{n+m} with j in {1,2,3,4} chosen so that H^(j)_{n+m} is nonsingular at the
near-end orders, and trailing (not leading) minors of its inverse; b large so explicit vectors exist.
Checked 12-23: complementary-minor (non-principal Jacobi) bases H^(1)_{n+k-1}, H^(0)_{n+k/2} are singular at the
near-end orders for large k, so no fixed small-shift base works there.
Most promising uniform route for k < b: last-digit reduction. For n = bq+rho and k < b, s(i+j+k) with i=bi'+r,
j=bj'+u has carry e = floor((r+u+k)/b) in {0,1,2}, so H^(k)_n is a block matrix in H^(0)_q, H^(1)_q, H^(2)_q
plus constant blocks; block row/column differences give W_q, W^(1)_q (valuation matrices, Theorem shiftW) and
rank-one J terms, as in Section 4 (Lemma red) for k=1.  Then det H^(k)_n = (power) * det(base) * det(small Gram
system in phi, psi, chi, sigma, alpha, beta), uniformly in k.  Needs: the residue pattern of carries for each
(rho, k), and the q-level Gram data already proved (Sections 4-8).  Not started.

## 2026-12-23 late: proof of the rule for all k<b (to be written up)
Reduction (n=bq-j or bq+rho): row/col differences of classes -> M = M0 + U C U^T, U=[f0 f1], C=[[k,1],[1,0]];
det M = -det[[M0,U],[U^T,[[0,-1],[-1,k]]]]. M0 = M0A (classes 0..m, m=b-k) (+) M0B (chain classes m+1..b-1, = c K(x)W1 blocks).
Formulas (verified exactly, scripts red0f.py redj1.py redjk.py redjk0.py redp1.py redp2.py):
 j=0 : +-c^{(b-1)q} D_q^m D1_q^{k-1} h_q [1+(b-k-tau)phi_q], tau=[sig_q m(m+1)-sig1_q k(k-1)]/(2c)
 j=1 (k>=3): +-c^{(b-1)q-2} D_q^m D1_q^{k-3} T_q G1_{q-1}^2
 j=k-2 (k>=4): +-c^{(b-1)q-k+1} D_q^m D1_{q-1}^{k-3} T_q G1_{q-1}^2
 j=k-1: +-c^{mq+(k-1)(q-1)} D_q^m D1_{q-1}^{k-1} h_q [1+(b-k-tau')phi_q], tau' with sig1_{q-1}
 j=k : +-c^{(b-1)q-k+1} D_q^{m-2} D1_{q-1}^{k-1} * D_q^2 Psi,
       Psi = h_{q-1}+(h_q+lam T_q)D_{q-1}/(cD_q)+lam T_{q-1}+T_q m^2 G_{q-1}^2/(c^2 D_q^2)-2m G_{q-1} gam_{q-1}/(c D_q), lam=b-k-tau'
       Psi = (h_q^2/T_q)[(1+lam phi)X + (phi m g/c - beta)^2], X = phi*Y, Y = D_{q-1}/(cD_q)+T_{q-1}/T_q = (r+1)/(c delta r r)>0 via Prop inv (q-1 in D); q in D: Psi=h_{q-1}
 rho=1 (n=bq+1): +-c^{(b-1)q} D_q^m D1_q^{k-1} Psi1, Psi1 = h_{q+1}+lam T_{q+1}+c delta(h_q+lam T_q)-2m g gam_q - m^2 g^2 T_q (lam=b-k-tau);
       Psi1/(Phi/D) = lam+theta_{q+1}+[(theta_q-theta_{q+1}) - m^2 Delta/c - 2m omega/(c delta T^2)]/(r+1) > 0 (as in Prop Tset)
 rho in {2,m-1}, m>=3, q in D: +-c^{(b-1)q+[rho=m-1](m-3)} D1_q^{k-1} D_p^{m-3} G_q^2 Phi_q (p=q or q+1)
New lemma: G1_m=det[W1_{(m+1)xm}|1] !=0 iff m in D u (D-1); recursions G1_{bq-1}=+-D_q^{b-1}G1_{q-1}, G1_{bq}=+-D_q^{b-2}D1_qG_q, G1_{bq+b-2}=+-D_{q+1}^{b-2}D1_qG_q, else 0.
Coverage: e=bq (q in D): j in {-2..1,k-2..k}; e=bq-1 (q in D+1): j in {-1..1,k-2..k+1}; j=k+1 = rho=m-1 at q-1; rho=2 with m<=2 = j=k or k-1 at q+1.
