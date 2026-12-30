# Uniform step, shifts 5-21: verdict (c), 2026-12-23
Shared step: k=3j+r reduces to P^{(j+1,mu)}/Phi > 0 for pair (H^{j+1},W^j) (mu=2 for r=1, mu=1 for r=2), and theta^(k) = P(1+sigma/2)/Phi.
Facts used: theta_q, theta_{q+1} (H-level), sigma_q, sigma_{q+1}, G_q (W-level), jac identities.
Produced: theta, sigma, gamma of new triple.
Convex lemma (uniform, proved): if D_q T_{q+1} and D_{q+1} T_q same sign, P/Phi >= x+2mu-3-(mu^2/2)max sigma+min theta.
Non-convex: needs sign coherence (CS). Survey m<=31, q<70 (an5.py, this file's script in shell history):
 - CS holds in all 530 non-hat records.
 - CS fails in all 169 records of the hat family m=3^a(3m'+2), q=3^a(3q'+2).
 - Smallest example: m=2,q=2 (pair (H2,W1)): r'=-3/4, beta'=-1/2, Y=-1/2.
 - theta>=1 alone insufficient: MT fails first at m=2 (deficit -0.866).
In hat family P stays positive (min P1=1.5, min P2=2) via closed-form cancellation (r'+1 and numerator both ∝ a).

## Hat family, exact form (hat.py, hat_all.jsonl; 169 nondegenerate records, 87 degenerate skipped)
Y = G_q gamma_q / Phi = -1/(3^{a+1}-1) exactly (a=0: -1/2 in 149; a=1: -1/8 in 18; a=2: -1/26 in 2).
With U = X1(sigma_{q+1}-sigma_q) = T_{q+1}G_q^2/(D_{q+1}Phi), V = X1(theta_{q+1}-theta_q) = -D_q gamma_q^2/(T_q Phi):
  P/Phi = x+2mu-3 + 2mu/(3^{a+1}-1) + theta_q - (mu^2/2) sigma_{q+1} + V + (mu^2/2) U.
Observed: a=0 U in [-3/8,-1/4], V in [-2,-5/6]; a=1 U~-0.02, V>=-1.875; a=2 V>=-1.87.
If Y identity + V>=-2 + U>=-3/8 + sigma<=1 + theta>=1: a=0 P2/Phi>=1/4, P1/Phi>=5/16 -> closes.
a>=1 needs theta_q>=3 (observed) or sharper U,V.
Open: prove Y identity (general-level structure at hat index) and the U,V bounds, and whether they propagate.

## Y recursion along 3-scaling
Y_a = -1/(3^{a+1}-1) satisfies |Y_{a+1}| = |Y_a|/(3+2|Y_a|) (1/2 -> 1/8 -> 1/26): Mobius map under (m,q)->(3m,3q).
So the inductive package needed: theta>=1, sigma<=1 everywhere; at hat indices exact Y plus U>=-3/8, V>=-2.
Candidate proof route (b): show Y, U, V at (3m,3q) are Mobius images of those at (m,q) via tri(H^m,W^m), and a=0 base via the red7/red8 shapes.
hatz.py: common zero set across 12 hat records: T^{(3(m-1))}_{3q+2}, T^{(3m)}_{3q+2}, T^{(3m+1)}_{3q}, T^{(3m+2)}_{3q-1,3q} etc. (zero-set facts, consistent with known T zero sets).

## 12-23 round 2: the step for all k (final_step.py, check699.py, hat0v.py, hat1v.py, hatrec.py, bnd*.py)
Needed, predicted-nonzero (q,mu) pairs in survey m<=31,q<70: 3056.
(1) regular, r'>=0: convex lemma (proved). 454 pairs.
(2) regular, r'<0: Y^2 = r'(bA)(bB)/2 with b=X2, A=beta', B=Delta'. If (r'+1)beta'>=0 [fact M] then
    -1<r'<0: P/Phi >= x+2mu-3+theta_{q+1}-(mu^2/2)sigma_q  (AM-GM, since |r'|<1);
    r'<-1:   P/Phi >= x+2mu-3+theta_q-(mu^2/2)sigma_{q+1}  (symmetric, |1/r'|<1).
    Sign of Y not needed; beta', Delta' have opposite signs automatically when r'<0 (jac). M holds in all 606 pairs (8 with beta'=0).
(3) hat family m=3^a(3j+2), q=3^a(3u+2): P/Phi = x + theta^{(j+1)}_{u+1} - (3/2) sigma^{(j)}_{u+1} - (s_a/2)mu^2 + 3 s_a mu + c_a,
    s_a = 2*3^a/(3^{a+1}-1), c_0=-5/2, c_{a+1}=c_a+(3/2)s_a+2/((3^{a+1}-1)(3^{a+2}-1)). Exact in 338/338 pairs.
    a=0 derivation: theta_q=Th+1+(t-s)/2, theta_{q+1}=Th+1+(t'-s)/2, sigma_q=1-1/K, sigma_{q+1}=1-1/K', K=1+2s+t, K'=1+2s+t',
    Y=-1/2, and X1 solves X1(X1-1)=KK'/delta^2 with delta^2+4KK'=(K+K')^2, so X1*delta=-K. a->a+1: tri map (hatrec.py, sympy).
    Y_a = -1/(3^{a+1}-1).
(4) boundary T_q=0 or T_{q+1}=0 (958 pairs): if D_qD_{q+1}>0 square completion gives theta-sigma bound (252 records).
    D_qD_{q+1}<0 (227 records): B1 m=3m1,q=3q1+2 (T_q=0 by tri(b)): P/Phi = theta^{(m1)}_{q1+1}+(sigma^{(m1)}_{q1+1}-sigma^{(m1-1)}_{q1+1})/2+x+3mu-7/2-mu^2/2,
    exact 298/298 pairs (149 records). Remaining 78 records: lifts of B1 (m=0 mod 9, smallest (18,6)) and a T_{q+1}=0 family B2
    (m=1,q=2 / m=2,q=1 mod 3, smallest (16,5),(17,4)), closed forms not yet derived; offsets constant per class (bnd2.py).
(5) Phi=0: P!=0 in all 700 pairs; needs the structural argument (as in shift-7 case (i)).
Unproven ingredients: general-j versions of tri/W/red7/red8 structure lemmas; fact M; B2 and B1-lift closed forms; Phi=0 cases.

## Round 3: boundary complete (bndv.py, bndrec.py)
Correction: for T_{q+1}=0 the square-completion needs D_qD_{q+1}<0 (for T_q=0 it needs >0).
All 479 boundary records: 140 square completion; 339 closed forms, all exact:
 B1 (T_q=0) base m=3m1, q=3q1+2; B1' (T_{q+1}=0) base m=3m1, q=3q1+1; lifts (m,q)->(3m,3q) a=1,2.
 P/Phi = x + theta^{(m1)}_{q1+1} + A/2 - B/2 - (s_a/2)mu^2 + 3 s_a mu + c_a - 1,
 A = sigma^{(m1)} at q1+1 (B1) or q1 (B1'), B = sigma^{(m1-1)}_{q1+1}; same s_a, c_a as hat.
 Lift laws: w invariant, g -> g/L0 (B1) or g/L1 (B1'), rho -> rho L1/L0 (resp. L0/L1), L_i = 1+sigma_i+2 sigma*.
Phi=0 (350 records): (e,T_{q+1},G)=0 -> P = D_q h_{q+1}; (d,T_q,G)=0 -> P = c D_{q+1} h_q (lower det, induction);
 G=0 only (173) -> sigma_q=sigma_{q+1}, P = -D_q gamma_q^2/T_q, nonzero iff gamma_q != 0 [fact Z].
Open: fact M, fact Z, general-j structure lemmas.

## Fact M reformulated
bA = X2 beta' = c D_{q+1} gamma_q^2/(T_{q+1} Phi), bB = c T_q G_q^2/(D_q Phi). So M <=> when D_qT_{q+1} and D_{q+1}T_q have opposite signs, sign(Phi) = sign(D_{q+1}T_{q+1}).
Since T^{(3m-2)}_{3q+1} ~ D^{(m-1)}_q Phi^{(m)}_q, M is the sign rule for T at the next level.
Class (m=3j+1, q=3u): r'_up = (r_low+1)(1+3 sigma^{(j)}_u)/Delta^{(j)}_u exactly (checked on table factM.py), so M there needs
 |r_low+1|(1+3sigma)/|Delta| >= 1 when negative, and theta_{3u+1} >= theta_{3u} when r'_up<-1 (a lower-level inequality).
Smallest nonconvex non-hat record using M: (m,q)=(2,1): r'=-1/3, beta'=1/2. First with r'<-1: (4,3), r'=-8, beta'=-1/4.
Smallest Phi=0 G-only (fact Z): (12,3).

## M in class m=3j+1, q=3u (derived)
theta_{3u} = theta^{(j+1)}_u + 2 - (3/2)sigma_u, theta_{3u+1} = P^{(j+1,2)}_u(1+sigma_u/2)/Phi_u, so
beta'_up = beta - bracket_low = (r beta + 2Delta + 2W')/(r+1) = (z+2G)^2/(2 D_u D_{u+1} (r+1)), z = D_u gamma_u/T_u.
r'_up = (r+1)(1+3sigma_u)/Delta, so sign beta'_up = sign r'_up (identity).
Hence M in this class <=> r'_up not in (-1,0) <=> |Phi_low D_u|(1+3sigma_u) >= c G_u^2 |T_u| whenever Phi_low D_u T_u < 0.
Lower hat records give r'_up = K(1+3sigma)>0 (convex). Remaining: this magnitude inequality.
factM2.py (j<=10, u<40): r'_up<0 in 73 lower records, always |r'_up| >= 6 (min at j=7,u=1); there r_low+1 in (1/2,1), Delta_low in [-1/2,-1/4...].
So class (1,0) M needs only a crude bound, e.g. (r_low+1) >= |Delta_low|/(1+3sigma) whenever lower r in (-1,0); margin factor 6.

## Round 4: fact M PROVED modulo general-j structure lemmas (maps.py, uu.py, uu_*.json)
U = X1 Delta' = T_{q+1}G^2/(D_{q+1}Phi), Ut = X2 Delta' = c T_q G^2/(D_q Phi); r' = U/Ut, U+Ut = Delta'.
Exact maps (verified exactly on 310 records m<26, q<40):
 (1,0) kappa=1+3sigma^{(j)}_u, (2,0) kappa=1+2sigma^{(j)}_u+sigma^{(j+1)}_u: U'=1/(kappa+Ut), Ut'=Ut/(kappa(kappa+Ut)), r'=kappa/Ut.
 (1,2) kappa=1+3sigma^{(j)}_{u+1}, (2,1) kappa=1+2sigma^{(j)}_{u+1}+sigma^{(j+1)}_u: U'=U/(kappa(kappa-U)), Ut'=-1/(kappa-U), r'=-U/kappa.
 (0,0) L_i=1+sigma^{(j-1)}_{u+i}+2sigma^{(j)}_u: U'=U/(L1(L0+Ut)), Ut'=Ut/(L0(L0+Ut)), r'=r L0/L1, beta' = beta_low.
 Sign identities (perfect squares): (1,0),(2,0): sign beta'=sign r'; (1,2),(2,1): sign beta'=-sign r'.
Invariant J: -sigma_q <= Ut <= 1 and -1 <= U <= sigma_{q+1}. Propagates through all five maps using only sigma in [0,1]
 (each check reduces to |Ut|<=kappa-1 or U<=kappa-1); hat (U=-1/K',Ut=1/K), boundary ((Delta,0)/(0,Delta)), (1,1) (Delta'=0) satisfy J.
J => M: (1,0),(2,0): r'<0 => Ut<0, |Ut|<=sigma<kappa => r'<-1, beta'<0. (1,2),(2,1): r'<0 => 0<U<=sigma<kappa => r'>-1, beta'>0.
 (0,0): lower M + |Ut|<L0. J holds in all 710 regular records of uu_*.json; sign identities in all 464 tested.

## Fact Z (proved modulo general lemmas, zz.py)
G-only Phi=0 records occur in class (1,1) (m=3j+1, q=3u+1) and its lifts (0,0).
(1,1): theta_{3u+1}, theta_{3u+2} = P^{(j+1,2)}_u(1+sigma_u/2)/Phi_u, P^{(j+1,2)}_u(1+sigma_{u+1}/2)/Phi_u, so beta' = -Delta^{(j)}_u/2;
 D'_{3u+1} ~ (G^{(j)}_u)^2 D^{(j)}_u != 0 forces G^{(j)}_u != 0, hence Delta^{(j)}_u != 0 and gamma' != 0.
Lift: gamma'/T'_{q+1} = gamma/T_{q+1} (general last3(a)); lower record is again G-only Phi=0 -> induction.
## Guard (guard.py) m<=60, q<160: 10708 needed predicted-nonzero (q,mu) pairs, all in the 7 keys
 convex 1876, nonconvex-M 1874 (J and M checked), hat-closed 1252, bnd-closed 2440, bnd-square 958, Phi0-Z 1150, Phi0-lower 1158; 0 failures, 0 unclassified.

## Round 5 (2026-12-24): complete proof draft, allk2.tex
- New exact identities (proved): T^{(k)}_n = c^{n-1} G^{(k)}_{n-1}; gamma^{(k)}_n = c^{n-1}(c D^{(k)}_n - 3 S^{(k)}_n);
  Phi^{(m)}_q = c^q G^{(m-1)}_q D^{(m)}_q (three-term Grassmann-Pluecker); S-version S0T1+cS1T0 = c^q G S^{(m)}_q.
- Hence P = d h1 + c e h0 + c^q G((x-3)D' + kappa_mu S') and, if Phi != 0,
  P/Phi = x-3+kappa_mu*vs + theta_i + c(1-1.5 vs)^2/(sigma_i - vs)  (vs = sigma^{(m)}_q), exact on 528 checks (fform.py).
- Positivity for all Phi != 0: direct if vs < sigma_i; else lifted families 3^a(m0,q0), (m0,q0) mod 3 in {(2,2),(0,1),(0,2)},
  handled by the recursion N_{b+1} = N_b p'/r' < N_b. Replaces J, maps, hat c_a, boundary closed forms.
- Zero sets of D, G, T proved for all t,k (Theorem zeros); Phi=0 iff G=0 or D'=0; G-only case vs > 2/3.
- Bookkeeping lemma proved by Walnut 8.0 (v2/walnut/book.txt, Command Files t2.txt): 9 statements TRUE; sanity variant FALSE.
- Abstract scheme (v2/scheme.py) reproduces the rule for k<400, n<1200.
- Referee runs: review_border/ (border, Gall, zeros), review_allk2/ (rest + Walnut + note lemma j-independence).

## Round 6 (12-24)
- Referee fixes (border G1–G4, M1–M2; allk2 fixes 1–3) applied to allk2.tex; hand proof of book P-cases merged.
- Independent re-read of fixes (review_allk2/REPORT_fixes.md): items 1–5 OK; (2,1) sentence and (1,2) justification corrected, q≥1 noted.
- bigcheck: k≤150, n≤200, 30199 cases, 0 bad. main2.tex 94 pp, no errors.
- Status: proof of the rule for b=3, all k, complete and checked.
