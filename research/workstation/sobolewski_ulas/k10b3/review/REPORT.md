# Referee report: sec8.tex, "The shift by ten" (Lemma H4, Lemma W3last, Theorem ten)

**Verdict: correct, with fixable gaps.** Theorem ten is proved. Two statements are wrong at u=0, which the theorem never uses. Some steps need one more sentence.

## Errors (wrong as written; harmless for Theorem ten)
1. **L176, H4(c), first claim at u=0.** T^(4)_0=0 (empty adjugate; \hat T_0=0), but 0∈D.
   Fix: "for u≥1, T^(4)_{3u}≠0 iff u∈D∪(D±1)". Hat2(b) is only stated for n≥1 anyway.
2. **L177, H4(d) at u=0.** \hat T_0=0, so \hatγ_0/\hat T_0 is undefined (in fact γ^(4)_0=1 while T^(4)_0=0).
   Fix: "If u≥1 and u∈D∪(D-1)". The lemma is only used for u≥2.

## Gaps (suggested wording)
1. **L180, H4(a) for all u.** The Schur step needs D^(1)_{n1}≠0. (a) is also used where D^(1)_{n1}=0: in the converse of (c), T^(4)_{3u}=T^(4)_{3u+1}=0 when u∉D∪(D±1), and T^(4)_{3u+2}=0 when u∈D+1.
   Add: "Both sides are polynomials in the entries of W^(1) (put generic Hankel entries) and of the (0,0) block, so we may assume D^(1)_{n1}≠0, as in Lemmas tri and Kmu."
   Exactness claim: correct. The pivot is principal, so det M=(-c)^{n1}D^(1)_{n1}·det K exactly. With Kmu exact, T^(4)_{3u}=(-1)^u c^{2u}(D^(1)_u)^2\hat T_u, T^(4)_{3u+1}=(-1)^u c^{2u}D^(1)_u\hatΦ_u and T^(4)_{3u+2}=(-1)^{u+1}c^{2u+1}D^(1)_{u+1}\hatΦ_u. This gives all three exact relations. Verified by computation.
2. **L186, H4(d).** Lemma intr53(a) assumes A'=FAF^T. Here the first-step row operation R (rows of class 2 += rows of class 1) acts on rows only, so A'=RFAF^T.
   Add: "A^{-1}1=F^T A'^{-1}(RF1), and RF1=Rê=ê, Fe_l=e_l."
3. **L214 and L216, ρ'=2.** "The identity for \hat P^2_u(0)/\hatΦ_u of the proof of Lemma H4(c)" is stated there only for u=3p, 3p+1. Say instead that it holds for every u with D^(1)_u\hat T_u≠0 and \hat r≠-1, hence for all u∈D∪(D-1), u≥1 (\hat r≠-1 ⇔ \hatΦ_u≠0, by (c)).
   For u=3p+2, the nonvanishing of the denominator is not stated. Add: K(\hat r+1)-\hatΔ\hat r=2a(1+2τ')/(1+τ')^2≠0, since a≠0 (Prop. q532). Hence Φ^(4)_q≠0.
4. **L222–223, ρ'=0, u=3p+2.** Same omission. Add: \hatΔ+K_0(\hat r+1)=2a(1+2τ)/((1+τ)(1+τ'))≠0.
5. **L216, u=3p.** \hatΔ=1/(1+2σ_p+σ^(1)_p) and s'=σ^(1)_{3p+1}=1 come from Theorem shiftW and Prop. Wt (t=1, ρ=1), not from Prop. q530. Cite them. Similarly, at L182 and L206, σ^(1)≤1 and σ^(3)≤1 are from Prop. Wt and Lemma W3.

## Minor
- L182: the positivity argument "applies to μ=2". It uses only the statements of q530(i),(ii) (signs of \hatβ, \hatδ, \hatω, \hat r+1) and the μ=2 identity (re-derived in SymPy). Nothing from inside the q530 proof is needed there.
- L182–183 (u=3p+2, μ=2). The values used from inside the q532 proof (\hat T_q/\hat T_{q+1}=-ϱ/2, \hatδ, \hat gγ̂/\hat T_{q+1}=a/(2(1+τ)), \hat g^2\hat T_q/\hat T_{q+1}) do not depend on μ. Redone by hand: P^2/Φ=\hatθ_u+x+1/2-τ/2=θ_{p+1}+x+3/2-(3/2)σ_{p+1}. Correct.
- L216 uses inside-proof facts of q530: \hat r<-9/2 (u=3p); \hat r≥-1/3 (3∤p) and ≥-2/3 (3|p) (u=3p+1). Both follow from the bounds |\hat r|>4.5 (resp. >7) and |\hat r|≤1/3 (resp. ≤2/3) in that proof. Correct.
- L226, degenerate case (2): "u∉D∪(D±1)" can be "u∉D∪(D-1)", since (D-2)∩(D+1)=∅.
- L202: citing [F2, Lemma 2.3] is unnecessary, because Theorem ten states no corank. It could also add the corank sentence like Theorems fivethree and sixseven.
- L184: θ^(4)_1=2, θ^(4)_2=5/2, θ^(4)_4=11/4, θ^(4)_5=31/12 and \hatΦ_1=-4 are correct.

## Verified by computation (own scripts, exact arithmetic, python-flint + SymPy)
- `chk_H4_W3last.py 85` (n≤258), 0 failures:
  - H4(a): the formulas with the exact signs above, and the three exact relations.
  - H4(c): zero sets (u≥1) and positivity.
  - H4(b) and H4(d) for 1≤u≤85.
  - W3last (a),(b): all ratios and σ values.
- `sym_closed.py` (SymPy, symbolic in \hatθ_{u+1}, \hat r, \hatΔ, \hatβ, \hat W, s, s', x), all differences 0:
  - the μ=2 analogue of (Phatpos);
  - the three exact relations;
  - Φ^(4)_q and P^(4)_q/Φ^(4)_q for ρ'=2 (L215–216) and ρ'=0 (L221–222);
  - the u=3p+2 specializations (L217, L223) and θ^(4)_{3u+1};
  - the two denominators above;
  - 3/4 minus the L223 fraction equals t(7t+3)/(4(1+t)(1+2t)) ≥ 0;
  - the only real root of 3+12t+11t²-4t³ is ≈3.63>3.
- `chk_ten.py 160` (q≤160, u≤52), 0 failures:
  - the reduction formulas for det H^(10)_{3q,3q+1,3q+2}: the ratio is ±2^k;
  - window and D^(3)≠0 claims, and that every needed order is general or one of the two degenerate cases;
  - ρ'=1 formula;
  - ρ'=2 and ρ'=0 closed forms against actual numbers;
  - all sign and bound facts used (\hat r<-9/2, \hat r≥-1/3 or -2/3, \hatΔ<3/7, signs of \hatβ and \hat W, signs of both denominators, q532 values);
  - P^(4)_q(x)≠0 at the actual x.
- `chk_direct.py 450`: for 1≤n≤450, det H^(10)_n≠0 ⇔ D∩[n-2,n+10]≠∅ ⇔ not(n, n+10∈G_l for some l). 0 mismatches.
- The author's check_shift10_b3.py and the other files in k10b3/ were not read or run.
