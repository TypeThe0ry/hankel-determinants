# Referee report on `uniform/allk.tex` (draft "Towards all shifts in base three"), 2026-12-23

Scripts are in this directory. `rc.py` is a self-contained exact library (python-flint; it does not exec the supplement) for D, S, G of W^{(t)} = [w(i+j+t+1)] and h, T, gamma of H^{(k)} = [s_3(i+j+k)], plus pair data and P^{(m,mu)}_q(x).
Run with `/root/ai-env/bin/python <script> <args>`. Logs: `chk_red_13_18.log`, `chk_hat_60_90.log`, `chk_zero.log`, `survey_*.log`.

## Summary verdict

The algebra is largely right, and the step's shape (basic identity -> two bounds -> J/M invariant -> hat and boundary closed forms) holds up numerically everywhere I tested. The draft is **not yet a proof**, though:
* it has six concrete errors (wrong statements). All six can be repaired, and none of them breaks positivity at needed orders in the tested range;
* it has more unproven steps than the final paragraph lists.

| Item | Verdict |
|---|---|
| Lemma basic | correct |
| (UUt) identities | correct |
| Lemma twobounds (a) | correct |
| Lemma twobounds (b), (c) | **error at beta'=0** (statement too strong; easy fix) |
| Lemma Wall | correct (table checked up to sign, t<=45, n<=80); the induction is only implicit |
| Lemma triall | correct, except that the gamma/T claim needs one more hypothesis (minor error) |
| Lemma red7all | correct, including all powers of c (checked j<=13, q<=18) |
| Lemma red8all | **error**: every det power is one factor c too high; the T powers are right |
| Lemma lastall | correct |
| Prop hatall, a=0 | correct, except the claim "regular => G,gamma != 0" (**unjustified**, fixable) |
| Prop hatall, a>=1 | **gap** (admitted); a short induction closes it (sketch below) |
| Prop bndall (a) | correct |
| Prop bndall (b) | a=0 correct (it needs general-j last3(b),(c), not stated); lifts a>=1 are a **gap** |
| Prop bndall (c) | **gap** (admitted), and the proof sketch is **false** as written |
| Prop phi0all | the three formulas are correct; the case list is **not exhaustive** (error/gap); gamma!=0 is an admitted gap |
| Prop maps | maps correct (exact on all tested records); the proof has a **gap** at beta'=0 and for boundary lower pairs; the sign identities are **false** at beta'=0 |
| Prop Jall | the J propagation inequalities are correct (they need only sigma>=0, sigma_0<=1, and J below); the stated "consequence" is **false** at beta'=0; class (1,1) is missing; there is no base case |
| Final paragraph | the list of what is missing is **incomplete** (see section 8) |

---

## 1. Lemma twobounds

**Lemma basic and (UUt)** check out term by term with c=2. One example: Y^2 = G^2 gamma^2/Phi^2, and X1 X2 Delta' beta' = c G^2 gamma^2/Phi^2, so Y^2 = (1/2) X1 X2 Delta' beta'. This and the U', U~' identities are verified symbolically.

**(a)** Correct. Both rewritings are right:
* the beta',Delta'>=0 case: theta_1 + X2 beta' - (mu^2/2)sigma_1 + (mu^2/2)X1 Delta';
* the <=0 case: the symmetric rewriting.

AM-GM gives X2 beta' + (mu^2/2) X1 Delta' >= 2 mu sqrt(X1 X2 beta' Delta'/2) = 2 mu |Y|. The sentence "If X1X2=0 ..." is vacuous: regular means d,e,T0,T1 != 0, so X1,X2 != 0. (a) does not use sigma in [0,1].

**(b), (c)**: the rewritings and the AM-GM steps are correct. One step is false: the proof says "since r'<0, (UUt) shows that beta' and Delta' have opposite signs". From Y^2 >= 0 and X1X2 < 0 one gets only beta' Delta' <= 0. When **beta'=0** (that is, gamma=0), Delta' can have either sign, Y=0, and in (b):

P/Phi = x+2mu-3+theta_1-(mu^2/2)sigma_0 - (mu^2/2) X2 Delta'

with X2 > 1. This is below the claimed bound whenever Delta' > 0. (c) fails the same way when Delta' < 0.

* **This configuration is real.** Regular pairs with r'<0 and beta'=0 occur at m>=2: (5,3), (3,6), (15,9), (19,2), (20,6), (22,2), (27,54), (28,2).
  * At (5,3): d=-7, e=-2, T0=-8, T1=32, Phi=-192, G=2, gamma=0, theta_0=theta_1=11/4, r'=-7.
  * At (3,6): r'=-10/37, gamma=0.
  * In all of these, Delta' happens to have the sign the bound needs (`survey_*.log`, key `beta'=0 with r'<0`).
* **Fix.** In (b) assume "beta'>0, or beta'=0 and Delta'<=0"; in (c) assume "beta'<0, or beta'=0 and Delta'>=0". In the applications this follows from the class, as section 6 shows.

## 2. Lemma Wall

* **Block structure.** Correct: r+r'+tau+1 in {3,6} gives W^{(s)} and W^{(s+1)} on the stated classes.
* **Table.** Correct up to sign. `chk_wall.py 45 80` compares |D^{(t)}_n| with the predicted value for all t<=45, n<=80 (3720 cases): 0 failures. In the same run, sigma^{(t)}_n = 1-1/kappa resp. 1, D=0 => S=0, and 0<=sigma<=1 all hold with 0 failures. The signs are not uniform; `chk_wall.py` counts both signs in every cell, so "up to sign" is necessary.
* **Proof.** The step "D^{(t)}_n(c) is either identically zero or nonzero at c=1" needs an explicit induction on n (all t at once). Reasons:
  * kappa >= 1 needs sigma >= 0 of the blocks one level down;
  * in a kappa entry with a vanishing lower D, one needs S=0 for that lower D;
  * for t=0,1,2 (s=0) the lemma refers to W^{(0)}, W^{(1)} itself at orders q, q+1 < n (for n>=1).

  The induction is straightforward, but it should be written. This is minor.

## 3. Lemmas triall, red7all, red8all

### j-independence

Genuine in all three:
* the block patterns use only s_3(3z+a) for a in [0,6] and s_3(z+1) = s_3(z)+3-c w(z+1) with z = i'+j'+j;
* Kmu needs H^{(j)}_p = H^{(j+1)}_p - 3U + c W^{(j)}_p, which holds;
* the jac identities come from Lemma tools(iii).

I re-derived all three block patterns by hand.

### Powers of c (exact check)

`chk_red.py 13 18` (j<=13, q<=18) computes det/formula and T/formula and reads off the power of 2. Results, with exponents written as c^{2q+offset}:

| formula | exact power | draft |
|---|---|---|
| triall T^{(3j)}_{3u}, T^{(3j)}_{3u+1} | (-1)^u c^{2u} (sign exact) | ok |
| red7all det/T at 3q, 3q+1 | c^{2q} | ok |
| red7all det/T at 3q+2 | c^{2q+1} | ok |
| red8all T at 3p, 3q+1, 3q+2 | c^{2p}, c^{2q}, c^{2q+1} | ok |
| red8all **det** at 3p | **c^{2p}** | c^{2p+1}: wrong |
| red8all **det** at 3q+1 | **c^{2q}** | c^{2q+1}: wrong |
| red8all **det** at 3q+2 | **c^{2q+1}** | c^{2q+2}: wrong |

The derivation matches the numbers. For example, at 3p:

det = (-c)^p ( D^{(j+1)}_p c^p D^{(j)}_p (h + (1 - sigma^{(j)}/2)T) + (1/c) S^{(j+1)}_p c^p D^{(j)}_p T ) = ± c^{2p} D D (h + lambda T).

With the draft's powers one would get theta^{(3j+2)} = c(...), which contradicts the formulas theta_0 = Theta+1+(t-s)/2 that the draft uses in hatall. With the corrected powers everything is consistent.

**The ratios T_{n+1}/T_n used in the draft are right.** For example |T_{3u+3}/T_{3u+2}| = c|D^{(j+1)}_{u+1}/D^{(j+1)}_u|.

### Other points

* **j=0.** All formulas also hold for j=0, with H^{(0)} = [s_3(i+j)] (included in the check). The draft states red7all and red8all only for j>=1, yet uses red8all with j=0 in hatall at m = 2·3^a (Theta = theta^{(1)}_{u+1}). The maps at levels 1 and 2, which the J-induction needs as its base, also use j=0. **Gap**: the lemmas should be stated for j>=0.
* **When the shown D vanishes.** In every tested case where the D-factor is zero, T (and det) are zero too. So the formulas hold as polynomial identities, but the draft states them only "whenever D != 0". For the claim "theta>0 at every n with T!=0" one needs the polynomial versions, which follow from the generic-matrix argument of Lemma tri. Minor gap.
* **triall gamma claim.** The hypotheses (D^{(j)}_u != 0, h^{(3j)}_{3u+1} != 0) do not exclude T^{(j)}_{u+1} = 0. Then the ratio identity is meaningless, and the proof (solving through (H^{(j)}_{u+1})^{-1}) breaks. Example: j=1, u=3 gives gamma^{(3)}_9 = -4096, T^{(3)}_{10} = 0, gamma^{(1)}_3 = 4, T^{(1)}_4 = 0; there are 26 such cases for j<=9, u<=14. The cross-multiplied identity gamma^{(3j)}_{3u} T^{(j)}_{u+1} = gamma^{(j)}_u T^{(3j)}_{3u+1} holds in all 135 tested cases. **Fix**: add T^{(j)}_{u+1} != 0, or state the cross-multiplied form. The G-claim of triall is fine (93/93).

## 4. Lemma lastall and the a=0 hat proof

**lastall**: correct. F e_l = e_l for l = 3u+2, the class-2 rows give z_2 = (a/c) W^{-1} 1, and gamma = (v/c)T holds even when T = 0. Verified 104/104 (both formulas; j<=9, u<=14).

**hatall, a=0.** Checked line by line:
* sigma_0 = 1-1/K and sigma_1 = 1-1/K' (Wall, tau=1, rho=2 and rho=0);
* theta_0, theta_1 from red8all, so beta' = -delta/2;
* |r'| = K/K', so X1 = -K/delta, X2 = K'/delta, Y^2 = 1/4;
* sign Y = sign(T1 X2/T0) = sign(beta' delta) = -1;
* X1(theta_1-theta_0) = -K/2, X1(sigma_0-sigma_1) = 1/K', U' = -1/K', U~' = 1/K;
* the final constant.

All correct.

**Error in a justification.** "regularity gives G != 0, gamma != 0" is not implied by the definition of regular (d,e,T0,T1,Phi != 0). By lastall, G = e v/K' and gamma = (v/c)T1, so both vanish exactly when v = G^{(j+1)}_u = 0. In that case:
* delta = 0, so Delta' = beta' = Y = 0;
* |r'| = K/K' = 1, so r' = ±1;
* Phi != 0 forces r' = +1, and then the claimed Y = -1/2 and the closed form are false;
* positivity still follows from twobounds (a).

No regular hat pair with G = 0 occurs for m<=60, q<=90 (`chk_hat_60_90.log`). **Fix**: treat v = 0 separately as above.

**Numerical check of the whole proposition** (m<=60, q<=90, 456 regular hat records: a=0: 396, a=1: 53, a=2: 6, a=3: 1). The closed form for P/Phi, Y = -1/(3^{a+1}-1), U' = -1/K' and U~' = 1/K (a=0) are all exact. Positivity P/Phi >= Theta + 1/2 follows from s <= 1, because (5/2)s_a + c_a >= 0 and 4 s_a + c_a >= 3/2 for all a (c_a increases and s_a > 2/3).

**a>=1 (admitted gap): it closes in a few lines.** Put A_a = X1 sigma_0 + X2 sigma_1, u_a = X1 and v_a = X1(1-sigma_0). The (0,0) lift with L_i = p + sigma_i, p = 1 + 2 s_a, gives:

1. A_{a+1} = 1 - 1/(p + A_a). Since A_0 = 1 = s_0, induction gives A_a = s_a, and N_a := p + A_a = 1 + 3 s_a.
2. Y_{a+1} = Y_a/N_a, **with sign**. Use G_new/e_new = G/(e L_1) and gamma_new/T1_new = gamma/T1 (triall), and T1_new/T0_new = T1/T0 exactly (same epsilon_q). Then (3^{a+1}-1)(1+3 s_a) = 3^{a+2}-1.
3. u_{a+1} = ((2+2 s_a) u_a - v_a)/N_a and v_{a+1} = u_a/N_a. Write u_a = -(K + kappa_a)/delta and v_a = -((1-s_a)K + nu_a)/delta. The coefficient of K stays 1 because the coefficient 1-s_a satisfies 1/(1+3 s_a) = 1-s_{a+1}. Also kappa_0 = 0, nu_0 = 1, kappa_{a+1} = ((2+2 s_a) kappa_a - nu_a)/(1+3 s_a), nu_{a+1} = kappa_a/(1+3 s_a). These give kappa_{a+1} - kappa_a = -4/((3^{a+1}-1)(3^{a+2}-1)), which is exactly the stated recursion for c_a. I checked a = 0, 1, 2 by hand.

## 5. Proposition maps

**The five maps.** All exact on every tested record, including lower boundary pairs (m<=30, q<=64; `survey_*.log`, key `map`; every entry True).

**The four perfect squares.** Verified symbolically, together with the derivation of each beta' from Lemma basic (`chk_squares.py`, all differences simplify to 0):
* (1,0): r beta + 2Delta + 2W = (z+2G)^2/(2DD');
* (1,2): beta + 2r Delta - 4Y(r+1) = (G T1 - gamma D')^2/(T0 T1 D'^2);
* (2,0): r beta + Delta/2 + 2Y(r+1) = (z+G)^2/(2DD');
* (2,1): beta + r Delta/2 - 2Y(r+1) = (G T1 - 2 gamma D')^2/(4 T0 T1 D'^2).

The |r'| computations from Wall and red7all/red8all are right; I redid all four.

**Errors and gaps:**
* **Sign identities false at beta'=0.** "sign beta' = sign r'" in (1,0), (2,0) and "sign beta' = -sign r'" in (1,2), (2,1) fail when the square vanishes. Counterexamples: (5,3) in class (2,0) (beta'=0, r'=-7); (19,2), (22,2), (28,2) in class (1,2) (beta'=0, r'=-1/4); (7,3), (16,3), (22,6) in class (1,0) (beta'=0, r'=5). Correct statement: sign beta' ∈ {0, ±sign r'}.
* **Gap in the sign of r'.** The proof gets the sign of r' only from Y'^2 = (1/2) X1' X2' Delta' beta', which says nothing when beta' = 0. The maps themselves still hold in all 9 such records found, so the statement looks true, but those cases need another argument, for example exact signs in Wall and red7all/red8all. In class (0,0) no such argument is needed: the Wall signs for rho=0,1 at tau=2 are both (-1)^u det(W^{(j)}_u)^2 · D^{(j-1)}_{u+rho}, and T^{(3j)}_{3u}, T^{(3j)}_{3u+1} share epsilon_u, so r'_new = r L0/L1 exactly.
* **Lower pair must be regular.** The maps are stated, and proved, only for a regular lower pair. Jall uses them for boundary lower pairs, with the conventions (Delta,0) and (0,Delta). The formulas remain true there: I re-derived beta' for lower T0=0 in (1,2) as beta' = (2e/d)(gamma/T1 - G/e)^2, and for lower T1=0 in (1,0) as beta' = rho~(w~ + g~/rho~)^2 with sign(de) = sign Delta. The numerics agree (keys `lower bnd0`, `lower bnd1`). This case should be added to the proposition.

## 6. Proposition Jall

**The J inequalities.** Correct; I checked each one:
* **(1,0), (2,0):** kappa - 1 >= sigma^{(j)}_u >= -U~ gives kappa + U~ >= 1 and 0 < U' <= 1 = sigma_1'. If U~ < 0, then U~' >= -sigma_0' iff |U~| <= kappa - 1, which holds. If U~ >= 0, then U~' <= U~ <= 1.
* **(1,2), (2,1):** U <= sigma_{1,low} <= kappa - 1 gives kappa - U >= 1 and -1 <= U~' < 0; for U > 0, U' <= sigma_1' iff U <= kappa - 1; for U <= 0, |U'| <= 1.
* **(0,0):** L0 + U~ >= 1 + 2 sigma* >= 1. Then U~' >= -sigma_0' iff |U~| <= L0 - 1, and U' <= sigma_1' via U/(L0+U~) <= U <= sigma_1 <= L1 - 1. The draft leaves U~' <= 1 and U' >= -1 unstated, but both are trivial.
* **Hat pairs, a=0** (U' = -1/K', U~' = 1/K) and **boundary pairs** (Delta' ∈ [-sigma_0, sigma_1]) satisfy J.

Only sigma >= 0 and sigma_0 <= 1 are used, together with J of the lower pair. J held in every regular record tested.

**The consequence (stated) is false.** "-1<r'<0 and beta'>0, or r'<-1 and beta'<0" fails at (5,3), (3,6), (15,9), (19,2), (20,6), (22,2), (27,54), (28,2), where beta' = 0. The positivity argument survives: in classes (1,2), (2,1) Delta' = -1/kappa < 0, and in (1,0), (2,0) Delta' = 1/kappa > 0, which is exactly what the corrected twobounds needs. In class (0,0), beta' = beta_low and sign Delta' = sign Delta_low are inherited. With the corrected twobounds the consequence should read with >= and <=; it then held on all 1087 tested regular records (key `twobounds applicable`).

**The (0,0) step "r'+1 and r+1 have the same sign".** Correct: |r| L0 < L1 iff |U~| < L0 when Delta < 0; when Delta > 0 and r < -1, |r'| > 1 iff |U~| < L0.

**Gaps:**
* **Class (1,1) is not treated.** These pairs have Delta' = 0, so G = 0, Y = 0 and U' = U~' = 0. By Wall and red7all, r' = d T1/(c e T0) = ±1 exactly: r' = -1 is the Phi=0 G-only class, and r' = +1 falls under twobounds (a). This is easy, but the draft's consequence only treats the five map classes. No regular (1,1) pair occurs in the tested range.
* **Lower pairs that are neither regular, boundary nor hat.** The draft does not discuss them. I checked:
  * lower d_l = 0 or e_l = 0 forces upper d = 0 or e = 0 in all five classes (via G^2 = D_u S_{u+1} - D_{u+1} S_u);
  * lower Phi_l = 0 makes an upper T vanish in classes (1,0)-(2,1);
  * in class (0,0), lower Phi=0 G-only gives upper Phi = 0 (L0 = L1);
  * the remaining Phi=0 patterns propagate a zero of d, e or T.

  This works only because the Phi=0 patterns are those observed (see section 7). That classification is unproven.
* **No base case.** The J-induction runs at levels 1 and 2, where j=0, and the draft states its lemmas only for j>=1. At level 1 the lower pair of (1,q) is (1, floor(q/3)), so the induction is on q. The maps hold numerically at m=1,2 (for example (1,6), (2,6), (2,1)).

## 7. Propositions phi0all and bndall

**bndall (a).** Correct, including the square completion and the sign conditions de > 0 resp. de < 0.

**bndall (b).**
* a=0: correct. It follows from the general-j forms of last3(b),(c):
  * gamma^{(3j)}_{3u+1}/h^{(3j)}_{3u+2} = D^{(j)}_u/G^{(j)}_u = G^{(3j-1)}_{3u+1}/D^{(3j-1)}_{3u+2};
  * gamma^{(3j)}_{3u+2} = (v/c) T^{(3j)}_{3u+3} and G^{(3j-1)}_{3u+2} = e v/K''.

  These are j-independent but **not stated in the draft**; triall states only the last3(a) analog. Verified 77/77 and 93/93.
* The closed form is exact for a = 0, 1, 2 (m<=60, q<=90: 792 + 90 + 12 records).
* Lifts a>=1: **gap** (only bndrec.py for a<=3). The same induction as in section 4 should close it.
* Positivity is not stated, but it follows: with A >= 0 and B <= 1, P/Phi >= Theta + 1/2 (mu=1) resp. >= Theta + 1 (mu=2) at a=0, and it improves with a.

**bndall (c).** Admitted gap, and the sketch is **false**. "T^{(k)}_n = 0 with D-factors nonzero occurs only at k=3j, n≡2 and at its lifts" fails for zeros that come from Phi=0 at the lower level. Example: T^{(4)}_{10} = 0 (k=4 ≢ 0 mod 3) while the red7all factor D^{(1)}_3 = -4 != 0, because Phi^{(2)}_3 = 0. More examples: (k,n) = (4,14), (5,10), (5,13), (4,28), ... (`chk_zero.log`). In these examples the corresponding upper pairs have d=0 or e=0, so (c) itself survives: all boundary records with d,e,Phi != 0 for m<=30, q<=64 are of type (a) or (b), with 0 unclassified. The proof of (c) must also handle the Phi_low = 0 zeros.

**phi0all.**
* The three formulas are correct, including P = -d gamma^2/T0 in the G-only case.
* **Not exhaustive.**
  * The pattern **d, e != 0, T0 = T1 = 0** (then gamma = G = 0) has Phi = 0 and **P = d h1 + c e h0 = 0 identically**. Examples: (m,q) = (8,5), (8,14), (8,23), (8,50), (8,59), (17,5), ...; there are 18 such pairs for m<=30, q<=60. These orders are all predicted singular by the conjecture (`chk_need.py`), so this is a bookkeeping issue and not a counterexample. Still, the proposition, and the final paragraph's "every pair", must exclude them explicitly.
  * Phi=0 with d = e = 0 (P ≡ 0) also occurs (302+ records). At red8all order 3q+1 the outer factor is D^{(m)}_q, not d, so this pattern is excluded only by neededness.
  * The pattern "all of d,e,T0,T1 nonzero, G != 0, Phi = 0" never occurred, but nothing excludes it.
* The G-only classification (m = 3^a(3j+1), q = 3^a(3u+1)) is admitted as unproven. It is consistent with the data: 126 G-only records, all in class (1,1) or its (0,0) lifts, all with gamma != 0. The a=0 argument (beta' = -Delta^{(j)}_u/2, with d = ±G^2 D != 0 forcing Delta != 0) is correct.
* **Phi != 0 with d = 0 or e = 0.** Not covered anywhere. Trivially P/Phi = theta_0 + x+2mu-3-(mu^2/2)sigma_1 (d=0) resp. theta_1 + x+2mu-3-(mu^2/2)sigma_0 (e=0), both > 0. No such pair occurred in the tested range, but the case should be stated.

At all needed orders tested (m<=25, q<=50; `chk_need2.py`), the outer factor is nonzero and P != 0. The patterns that occur are:
* regular;
* boundary;
* Phi=0 G-only;
* (d,T0,G)=0;
* (e,T1,G)=0.

P/Phi > 0 at the minimal x (mu=2, x=1 and mu=1, x=2) holds for every Phi != 0 pair with m<=30, q<=64.

## 8. The final paragraph

* **The zero rules hold.** The closed rules for D^{(t)}_n=0 and T^{(k)}_n=0 hold for t,k<=40, n<=80 (`chk_zero.log`, 0 exceptions).
* **The list of missing pieces is incomplete.** Besides "outer factors nonzero at needed orders" and "lower determinants in phi0all nonzero", the following are used but not proved, or are stated wrongly:
  1. hatall for a >= 1 (sketch in section 4) and the bndall (b) lifts;
  2. bndall (c), the boundary classification, whose sketch is wrong (section 7);
  3. exhaustiveness of the Phi=0 patterns: the (d,e!=0, T0=T1=0) pattern with P ≡ 0 must be shown non-needed, d=e=0 too, and "all nonzero, G!=0, Phi=0" must be excluded;
  4. gamma != 0 in the G-only Phi=0 case (classification m,q ≡ 3^a(3·+1));
  5. the sign of r' in maps at beta'=0, and the maps for boundary lower pairs;
  6. class (1,1) regular pairs (r' = ±1) in Jall;
  7. red7all, red8all and maps for j=0 (levels 1, 2, and the hat family at m = 2·3^a), and the base of the J-induction;
  8. the general-j analogs of last3(b),(c) used in bndall (b);
  9. the polynomial-identity form of red7all/red8all when the outer D vanishes. This is needed because "theta > 0 at level 3m-2, 3m-1" must hold at every n with T != 0, not only at needed orders;
  10. pairs with Phi != 0 and d = 0 or e = 0 (trivial, but missing);
  11. regular hat pairs with v = 0 (section 4);
  12. the red8all det powers, which must be corrected.
* **sigma in [0,1] for all W^{(t)} is justified** by Wall plus the implicit induction (section 2). theta > 0 is justified inductively, given 1-11 and the base levels 1, 2 from the note.
* **The zero rules are not enough on their own.** The claim that "these rules ... would complete the proof" needs more. The rules for D and T do not on their own give G != 0, gamma != 0, the Phi zero patterns, or nonvanishing of the lower h at the right indices; items 2-4 are needed as well.

## Minor issues
* hatall's statement uses K and K' before they are defined ("notation below").
* The "(2,2) is the hat family" remark in maps holds only for a=0; its lifts lie in class (0,0).
* twobounds (a): the case X1X2=0 cannot occur for regular pairs.
* The final paragraph says "provided theta>0 and 0<=sigma<=1 at the levels below". The step also uses sigma^{(m)} >= 0 at the same level, in x = 2 + sigma^{(m)}_q/2 for red8all. Wall covers it.
* triall's hypothesis on the gamma claim needs strengthening (section 3).

## Scripts
* `rc.py`: the library.
* `chk_wall.py`: Lemma Wall.
* `chk_red.py`: powers and signs in triall/red7all/red8all; log `chk_red_13_18.log`.
* `chk_last.py`: lastall, triall last entries, last3(b),(c) analogs.
* `chk_hat.py`: hatall; log `chk_hat_60_90.log`.
* `chk_bnd.py`: bndall (b).
* `chk_survey.py`: full survey with classes, maps, J, beta'=0, boundary types, Phi=0 patterns, positivity; logs `survey_*.log`.
* `chk_zero.py`: zero rules, and T zeros with k ≢ 0 mod 3.
* `chk_need.py`, `chk_need2.py`: neededness of the degenerate patterns.
* `chk_squares.py`: sympy check of the four squares.
