# b=3, k=10 exploration 23 Dec (k10.py)
H10 ~ M_A(1), m=2, (Sigma,W,next)=(H3,W3,H4): red10 formulas verified n<100 (same shape as red7, with W3/H4).
Needed orders: P^(4,2)_q(1+s3/2)/Phi>0 at all q<120 with Phi≠0 (values ≥2); Phi=0 with P≠0 at q≡1 (mod 3) and some q≡0,2.
To prove: need H4 base-3 lemma (H4 ~ M_A(1) for (H1,W1,H2): theta4 via P^(2,2) with (H2,W1)), last-entry lemmas for H4, W3; then case analysis like Props q71/q70.

## 23 Dec evening: k=10 progress and induction structure
- H4 (b=3) ~ M_A(1), m=2, (Sigma,W)=(H1,W1), next H2, Kmu mu=2. T4_{3u}~D1_u^2 That_u, T4_{3u+1}~D1_u Phihat_u, T4_{3u+2}~D1_{u+1} Phihat_u;
  theta4_{3u}=thhat_u+2-1.5 s1_u, theta4_{3u+1}=P^(2,2)_u(1+s1_u/2)/Phihat_u, theta4_{3u+2}= same at 1+s1_{u+1}/2.
  T4_{3u+2}/T4_{3u+3} = Phihat_u/(2 D1_{u+1} That_{u+1}); gamma4_{3u+2} = T4_{3u+3}(gammahat_u/That_{u+1} - G1_u/D1_{u+1});
  gamma4_{3u}/T4_{3u} = gammahat_u/That_u + 2 G1_u/D1_u.
- W3: at 3u+2->3u+3: D3_{3u+3}/D3_{3u+2} = -(1+3s1_{u+1})/nu^2, nu=G1_u/D1_{u+1}; sigma3_{3u+3}=3s'/(1+3s'); G3_{3u+2}/D3_{3u+2}=-1/nu.
  at 3u->3u+1: D3_{3u+1}/D3_{3u}=ghat^2/(1+3s), G3_{3u}/D3_{3u}=ghat/(1+3s), sigma3_{3u}=3s/(1+3s).
- q=3u+1: Phi4=0 (r=-1), P = -D3_q T4_{3u+2} (theta4_{3u+1}-theta4_{3u+2}) = D3 T4 Delta1_u/2 != 0 for u in D u (D-1).
- q=3u+2: P/Phi - x = thhat_{u+1} + [3(r+1)(1-s')(2+3s') + 5 Delta r (2+3s') + 2K beta - 4(2+3s')W]/(2(K(r+1)-Delta r)), K=1+3s',
  (r,Delta,beta,W)=(rhat,Deltahat,betahat,omegahat/(deltahat That_u^2)) of (H2,W1) at u (sym10b.py, checked chk10f.py).
  u=3p, 3p+1: signs from q530 give value > thhat_{u+1} (needs |Deltahat|<1/2 check for u=3p+1). u=3p+2 open.
- q=3u: closed form in sym10c.py (not yet checked against matrices).
- Induction structure: triples Q_m=(H^m,W^{m-1},W^m); Q_{3j}<-Q_j, Q_{3j+1},Q_{3j+2}<-Q_{j+1}. Algebra closes.
  inv_m.py: theta^m>0 for all m<=10, q<60; bracket P/Phi>lam+theta_{q+1} FAILS for m=2,5,6,8. state_m.py: W-part pattern uniform by (m mod 3, q mod 3);
  theta>=1 (>=1.5 for m>=2); r, beta, w signs not uniform for m>=4 -> need magnitude (box) invariant, possibly interval-arithmetic proof.
