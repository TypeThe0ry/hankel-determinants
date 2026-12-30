# b=3, k=6 (23 Dec) — PROVED in outline (red6.py, check6.py pass)
Reduction (classes mod 3, x=r+u+6): H6 ~ [[H2_{n0}, U, U],[U, 0, -cW2_{n1 x n2}],[U, -cW2, cW2_{n2}]], c=2.
 n=3q:   ∝ D2_q (c D2_q h2_q + 3 S2_q T2_q)   = D2^2 T2 (theta2 + 1.5 sigma2) c-ish
 n=3q+1: ∝ D2_q (c D2_q h2_{q+1} + 3 S2_q T2_{q+1})
 n=3q+2: ∝ T2_{q+1} (G2_q)^2,  G2_q = det[W2_{(q+1)xq} | 1]
Lemma G2 (b=3): G2_{3q}=±G_q D1_q^2, G2_{3q+1}=±D_{q+1}G1_q D1_q, G2_{3q+2}=±D_{q+1}G1_q D1_{q+1}; nonzero iff n in D∪(D-1)∪(D-2).
Proof of theorem: target sets match nonvanishing of D2 / G2; theta2>0 (Lemma hat2) or T2=0 with h2≠0 (twothm).
k=7 (b=3): H7 ~ M_A(x=1) with m=2 for pair (H^(2),W^(2)) -> needs H^(3) and (H^(3),W^(2)) facts. k=8 similar + W^(3).

## k=7 (b=3) status 23 Dec
Reduction verified (k7b.py, n<90): H7 ~ M_A(1) with m=2, (Sigma,W,next)=(H^(2),W^(2),H^(3)), no L part.
 n=3q: ∝ D2_q^2 (h3_q + (2-1.5 sig2_q) T3_q);  n=3q+1: D2_q P^2_q(1+sig2_q/2);  n=3q+2: D2_{q+1} P^2_q(1+sig2_{q+1}/2)
 P^2 = Section-10 P^mu (mu=2,b=3) with (H^(3),W^(2)) data.
H^(3) base 3: H3 ~ [[H1_{n0},U,U],[U,0,-cW1],[U,-cW1,cW1]] (same shape as k=6): theta3_{3u}=theta1_u+1.5sig1_u, theta3_{3u+1}=theta1_{u+1}+1.5sig1_u, T3_{3u+2}=0; T3≠0 iff n in D∪(D+1)∪(D-2).
P^2_q(t)/Phi_q positive at all needed q<55 (k7c.py), Phi_q=0 at q=3,9,15,21,27,51 (q=3u, u in D+1 or so) where P≠0.
TODO: per-class proof (q mod 3 × membership), intrinsic level-u computations as for k=5.

## k=7 (b=3) PROVED in outline 23 Dec (k7i.py: closed forms exact for all needed q<200, x=1,7/5)
P/Phi = lam + th3_{q+1} - 2 sig2_q + [beta3 - 2Delta3 - 2 om3/(delta3 T3_q^2)]/(r3+1)   (Sec10 formula mu=2,c=2), lam=x+1, x=1+sig2/2>=1.
H3 reduction X=[[H1_{n0},U,U],[U,0,-2W1],[U,-2W1,2W1]] via F=I-sum_{i!=0 mod 3}E_{i,i-1} (both sides), F1=ê, Fe_l=e_l.
 C=[[0,-2W],[-2W,2W]], C^{-1}=-(1/2)[[W^-1,W^-1],[W^-1,0]] => h3=detC*(h1+1.5 s1 T1), T3=detC*T1 (same detC for 3u and 3u+1).
 Last entries: H3_{3u+1}: aγ_u/T_{u+1}, a=1/th3_{3u+1}; H3_{3u+2}: D1_u/G1_u (needs G1_u≠0); H3_{3u+3}: (a/2)v1, v1=G1_u/D1_{u+1}, a=1/th3_{3u+3}.
 W2 last entries: W2_{3u+1}: v/(L+Delta), v=G_u/D_{u+1}; W2_{3u+2}: D1_u/G1_u; W2_{3u+3}: v1/K''.
Cases:
 (M) q=3u,u in D: P/Phi = th3_q + (x-1) + F/E, F=2(r+1)-2w/delta - w^2 L/(2 Delta delta^2), E=Delta+(r+1)L, L=1+sig_u+2sig1_u, w=g gamma_u/T_u>=0.
     3∤u: F>0,E>0; 3|u: F<0,E<0.  (sym7c.py identity)
 (B) q=3u, u=3p+1, p in D (Phi=0, G2=0): P = D2_q T3_{q+1}(th1_{u+1}-th1_u) = ... Delta_p/2 ≠0 (main.tex remaining subcase).
 (C) q=3u, u in D+1 only: P = D2_q h3_{q+1} ≠0.  (D) q=3u in D-3 only: P = c D2_{q+1} h3_q ≠0.
 (E) q=3u+1 (T3_{3u+2}=0): y=γ/T3_q=-G1_u/D1_u, g=G1_u/(D1_u K'), delta=G1_u^2/(D1_u^2 K') => P/Phi = th1_{u+1}+x+(1+s1_u-sig_{u+1})/2.
 (F) q=3u+2 (T3_q=0): y'=v1/2, g=-1/v1, delta=-K''/v1^2 => P/Phi = th1_{u+1}+x+(1+s1_{u+1}-sig_{u+1})/2.
 rho=0 orders: det ∝ D2^2(h3+(2-1.5sig2)T3) easy.
