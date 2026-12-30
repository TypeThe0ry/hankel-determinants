# b=3 shift 5 groundwork (23 Dec)
Observed (w2claim.py, exact dets): W^(t)_n=[1+nu_b(i+j+t+1)] is nonsingular iff D meets [n-1, n+t].
Checked t=0..3, b=3 (n<85), b=4 (n<70), b=5 (n<60), b=6 (n<50), b=7 (n<60): no exceptions.
t=0 is F2 Thm 1.3, t=1 is note3 Lemma (W1); t=2,3 new and unproved. t=2 is what k=5,b=3 needs.

## Proposition Wt (PROVED, wt_check.py passes b=3..9, n<60..90)
For 1<=t<=b-1, n=bq+rho, D^(t)_n(c)=det([nu(i+j+t+1)]+cU), up to sign independent of c:
 rho=0:      D_q^{b-t-1} D1_q^{t-1} (D_q D1_q + c((b-t)S_q D1_q + t D_q S1_q))
 rho=b-t:    same with D_q,S_q -> D_{q+1},S_{q+1} (D1_q kept)
 rho=1 (t<=b-2):     c D_q^{b-2-t} D1_q^t G_q^2
 rho=b-t-1 (t<=b-2): c D_{q+1}^{b-2-t} D1_q^t G_q^2
 rho=b-t+1 (t>=2):   c D_{q+1}^{b-t} D1_q^{t-2} G1_q^2
 rho=b-1 (t>=2):     c D_{q+1}^{b-t} D1_{q+1}^{t-2} G1_q^2
 other rho: 0 (at least two pairs of classes of unequal size).
Proof: sort by last digit; i+j+t+1 = b(i'+j')+r+r'+t+1, divisible by b iff r+r'=b-1-t (block W) or 2b-1-t (block W^(1)).
Low pairs {r,b-1-t-r}, high pairs {r,2b-1-t-r}; #unequal pairs = min(rho,b-t-rho)^+ + min(rho-b+t,b-rho)^+.
Needs: D=0 => S=0 for W (induction, same decomposition t=0) and W^(1) (W1sys); G1 lemma (sec6).
Consequence: nonsingular iff rho=0,q in D∪(D+1); rho=b-t, q in D∪(D-1); rho in{1,b-t-1}, q in D; rho in {b-t+1,b-1}, q in D∪(D-1).
For t<=3 this is "D meets [n-1,n+t]"; for t>=4 it is NOT (e.g. b=5,t=4,n=3 singular). sigma^(t)>=0.

## b=3,k=5 reduction (checked red5.py, p1chk2.py, n<130)
After the class differences: H^(5)_n ~ [[H1_{n0}+2U, U-cW1, U],[U-cW1, cW1, 0],[U,0,-cW2_{n2}]], c=2.
=> det H5 = (-c)^{n2}[D2 detM(2) + (S2/c) E], M(x)=[[H1+xU,U-cW1],[U-cW1,cW1]], E = d/dx det M.
 n=3q:   ±2^? [2 D2_q D1_q h2_q + T2_q(2 D2_q D1_q + S2_q D1_q - S1_q D2_q)]    (h2,T2 of H^(2)=[s(i+j+2)])
 n=3q+2: same with D1,S1,h2,T2 at q+1 (D2,S2 at q)
 n=3q+1: detM(x)/c^q = P(x) := D1_q h2_{q+1} + 2D1_{q+1}h2_q + ((x-1)D1_q - S1_q/2)T2_{q+1}
                         + 2((x-1)D1_{q+1} - S1_{q+1}/2)T2_q - 2 G1_q gamma2_q,  gamma2_q = det(H2_{q+1} with last column -> 1)
   (Schur through cW1_q, then DJ  S1_{q+1}D1_q - S1_qD1_{q+1} = G1_q^2.)
Need: (a) h2/T2>0 at n in D∪(D±1) [3q,3q+2 cases]  (b) P(2+sigma2_q/2)≠0 for q in D∪(D±1)∪(D-2), plus singular-W1 subcases q in D-2 (n=13,49,67).
Plan for (a): H^(2) in base 3 is the m=1 case of the sec6 reduction: theta2_{3q}=theta1_q+1+(sigma1_q-sigma_q)/2 etc.

## Residue 1 (n=3q+1) findings (pm1.py, lvl3.py, q<82)
P/Phi = lam+th2_{q+1} + [ (th2_q-th2_{q+1}) - Delta1/2 - om1/(delta1 T2_q^2) ]/(r1+1), Delta1=g1^2/delta1, alpha:=sig1_{q+1}-sig1_q = Delta1.
- q=3u+2 (u in D or D-1): EXACT closed form  P(t)/Phi = theta1_{u+1} + 1 + (3/2)(1-sigma_{u+1})  (t=5/2 since sigma2_q=1). Positive. Needs proof (root of det M_A(x) is intrinsic -> two-level reduction; or sign of om1).
  Reason it is clean: H^(2)_{3u+2}, H^(2)_{3u+3} both reduce to H^(1)_{u+1} (same theta1_{u+1}, T1_{u+1}).
  Heuristic: gamma2_{3u+2} = ± c^? G1_u D_{u+1} T1_{u+1} (Laplace on class-2 rows of the bordered rectangular matrix).
- q=3u, u in D (classes D,D-2): bracket terms all <0 and r1+1<0 -> Pmpos-type argument works, needs: th2_q<th2_{q+1}, delta1>0, om1>0, r1<-1.
- q=3u+1, u in D (classes D-1,D+1): bracket terms all >0, r1+1 in (0,1) -> works for q>=7; needs th2_q>th2_{q+1}, delta1<0, om1>0, -1<r1<0. q=1 direct (P/Phi=11/4).
- degenerate: q in D+1 only (3u, u in D+1... e.g. 3,9,21,27) and q in D-2 only (4,16,22): done (P = D1_q h2_{q+1}, resp. 2D1_{q+1}h2_q).

## 23 Dec: b=3 k=5 PROOF COMPLETE (outline), check_b3_shift5.py all pass (formulas q<~80, theorem n<400 mod p)
Intrinsic (sign-free) level-u computations via E e_last = e_last and Schur complements:
- q=3u+2 (u in D∪(D-1)): P(x)/Phi = theta1_{u+1} + x - 3sigma_{u+1}/2, Phi/(D1_q T2_{q+1}) = -(sig1_{u+1}-sig1_u)/(1+2sigma_{u+1}+sig1_u) ≠0 (G1_u≠0). sym2.py.
- q=3u (u in D, u>=1): delta1=g_u^2/K (K=1+2sig_u+sig1_u), g1=g_u/K, r1=(r_u+1)K/Delta_u < -1, omega1 sign = sign(omega_u+g_u^2T_u^2)>0, beta<0 -> Pmpos-type.
- q=3u+1 (u in D, u>=1): delta1=-D_{u+1}^2 K'/G_u^2 (K'=1+2sig_{u+1}+sig1_u), g1=-D_{u+1}/G_u, r1=-Delta_u r_u/((r_u+1)K') in (-1,0), omega1>0, beta>0. sym3.py.
- gamma2 formulas: gamma2_{3u}/h2_{3u+1}=(gamma1_u+g_uT1_u)D_u/P^1_u(x); gamma2_{3u+1}/h2_{3u+2}=(gamma1_u - (G_u/(2D_{u+1}))T1_{u+1})/(h1_{u+1}+lam T1_{u+1}).
Next: write sec7.tex (Section 11 "The shift by five in base three"), add checker to supplement, referee.
