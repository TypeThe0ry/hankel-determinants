# Referee report: note3/sec8.tex, subsection "The shifts by eleven and twelve"
(Lemma `W4` and Theorem `eleventwelve`, sec8.tex lines 231–255)

## Verdict

**Correct.** I found no false mathematical statement and no invalid step in Lemma W4 or in
Theorem eleventwelve. Every formula, case list and numerical bound in the subsection agrees with my
own exact computations (listed below). What needs fixing: one real gap in the written
justification (the general-μ / μ=1 formulas for N_2 and N_0 are stated without a derivation),
one statement whose scope is too wide as written ("only the last term can have the wrong sign"
is false for u=3p+2, which the text handles separately), and a few small wording slips.

## Errors (false statements / invalid steps)

None in the subsection.

Outside the subsection, but cited by it: **Lemma H4(c)** says "T^(4)_{3u} ≠ 0 iff u ∈ D∪(D±1)"
for all u ≥ 0. This fails at u = 0, where T^(4)_0 = 1ᵀadj(∅)1 = 0 although 0 ∈ D. The
subsection only uses H4(c) at orders m ≥ 1 (orders 3p with p ≥ 1, m = q+1, m = p+ρ ≥ 1 when
n ≥ 1, and T^(4)_{p+1}), so nothing here is affected. Suggested fix: "for u ≥ 1" in the first
claim of H4(c), or "n ≥ 1".

## Gaps in justification

1. **N_2, N_0 (line 248).** The text says that "the computation that gave the two displayed
   formulas for k=10 gives, for general μ, …", then displays N_2 and N_0 only for μ=1. But for
   k=10 that computation is itself only described ("by a direct computation", line 214); it is
   not shown. So the key identities for k=11 rest on an unshown computation (in effect, on the
   supplement).
   I checked both μ=1 identities exactly, against P^(4,1)_q and Φ^(4)_q computed from their
   definitions, for all u ∈ D∪(D−1), u ≤ 80 (q ≤ 242). They hold. I also checked the k=10
   (μ=2) displayed formulas over the same range as a control; they hold too.
   Suggested fix: write P^(4,μ)_q(x)/Φ^(4)_q as P^(4,2)_q(x)/Φ^(4)_q + 2(μ−2) − ((μ²−4)/2)·A
   − 2(μ−2)·B, where A = (S^(3)_qT^(4)_{q+1} + cS^(3)_{q+1}T^(4)_q)/Φ^(4)_q and
   B = G^(3)_qγ^(4)_q/Φ^(4)_q. Then give A and B in the hat quantities (they come from
   W3last(b)/(a) and H4(d)). Alternatively, at least state the general-μ numerators. Either
   way the reader can check N_2 and N_0 by hand. For example, for ρ'=2 one has
   N_2(μ=1) − N_2(μ=2) = −3Δ̂r̂ + 2Ŵ − (4+3s')(r̂+1).

2. **The 45/56 bound (line 251).** "≥ x+θ̂−45/56 … since 0 ≤ t ≤ 3" tacitly assumes
   f(t) = t²(2t−1)/(2(1+t)(1+2t)) ≤ f(3) on [0,3]. f is not monotone there:
   f′ = t(4t³+12t²+3t−2)/(2(1+t)²(1+2t)²), so f decreases on (0, ≈0.29). The bound is still
   true, because f ≤ 0 on [0,1/2] and f is increasing on [1/2,3]. In fact t = τ or τ' > 4/3,
   since σ_{p+1} > 2/3, and f is increasing there. Add half a sentence.

3. **Positivity of the subtracted fractions** in the u=3p and u=3p+1 bounds is used without
   comment. Examples: 4 − Δ̂r̂/(r̂+1) > 0; 4τ'−1 > 0; that 2−9s'² < 0, i.e. that the last
   term really is the "wrong" one, which needs s' > √2/3 and so τ' > 4/3; and that
   (7t²−4t−2)/(2(1+t)(4t−1)) is increasing on [4/3,3] with value 49/88 < 3/5 at t=3. All of
   these are true (sympy, see h_scalar.log), but one line each would help.

## Wording / minor issues

1. **Line 250, "Now only the last term of N_2, resp. N_0, can have the wrong sign".** This
   holds for u=3p and u=3p+1 only. For u=3p+2 the first three terms have mixed signs. Example,
   u=2: the N_2-term contributions are −0.65, +2.14, −1.86, −0.44 (i_signs32.log). That is
   why the text switches to the closed form there. Similarly, "the signs of the other terms
   being as for k=10" (line 252) refers only to u=3p and u=3p+1. Suggest: "For u=3p and
   u=3p+1 only the last term …; for u=3p+2 we use the closed form below."
2. **Line 248, "the needed u are the same, except that the degenerate case (2) now occurs for
   ρ=1".** For k=11 the order-3q+1 list is the union of the k=10 lists for ρ=1 and ρ=2: q lies
   in (D+1)∪D∪(D−1)∪(D−2)∪(D−3)∪(D−4). So both degenerate cases (1) and (2) occur at ρ=1.
   The sentence is correct in effect; it could say so explicitly. (I checked both degenerate
   values directly at u=3,4,9,16,21,22,27, see below.)
3. **Line 254 (k=12).** "3m or 3m+2 lies in [3p−2,3p+13] iff m ∈ [p−1,p+4]": for ρ=0 the
   interval is [3p−2,3p+12]. This is harmless, since 3p+13 ≡ 1 (mod 3), but cleaner to write
   [3p−2,3p+12] and keep the ρ=1 remark.
4. **Line 250, u=3p+1, ρ'=2 parenthesis.** "|Δ̂| ≤ 1/(1+τ') when 3∣p" is an equality
   (Δ̂ = −1/(1+τ') always). The "otherwise" branch gives the stronger
   K − |Δ̂||r̂|/(r̂+1) ≥ (4τ'+1/2)/(1+τ'). Fine, but it reads oddly.
5. **Line 250, u=3p+1, ρ'=0.** The first "≥" in −7(r̂+1)/(2(Δ̂+4(r̂+1))) ≥ −7/(2(4−|Δ̂|/(r̂+1)))
   is an equality (Δ̂ < 0). The final bound −7/6 is non-strict. Strictness of
   P/Φ > x−7/6 comes from θ̂ > 0, as the text says; fine.
6. **Lemma W4.** The phrase "(the first and the last formula when the D in the denominators of
   the σ are not zero; otherwise D^(4)=0)" is correct. It would be clearer to give the
   polynomial forms, e.g. D^(4)_{3q} = ±[(D^(1)_q)²D^(2)_q + 2D^(1)_qS^(1)_qD^(2)_q +
   (D^(1)_q)²S^(2)_q], which hold unconditionally (checked).
7. **The theorem states no corank**, unlike Theorem sixseven. The reduction cites
   [F2, Lemma 2.3], which gives the corank as a corollary. If wanted, add "and the corank is
   the distance to the nearest nonsingular order" for consistency.

## Step-by-step check (summary)

- **W4, block structure.** i+j+5 ≡ 0 (mod 3) iff r+r' ∈ {1,4}. This gives W^(1) on the class
  pair {0,1} and W^(2)_{n_2} on class 2. The class sizes, det N, 1ᵀN⁻¹1, the Lemma rk1 step,
  the unequal-pair case and the bordered-determinant block analysis are all correct. Zero
  sets: hand derivation and computation agree.
- **k=11 reduction.** The values of s_3(3y+x') for x' = 11..15 are right, and the
  substitution into the red8 pattern (H^(3), W^(3), W^(4)) is right. λ is correct, and so are
  x = 2 + σ^(4)_q/2 and the definition of P^(4,μ).
- **k=11 case lists.**
  - Order 3p: p ∈ (D+1)∪D∪…∪(D−3).
  - Order 3q+2: q ∈ D∪…∪(D−4).
  - Order 3q+1: q ∈ (D+1)∪D∪…∪(D−4), i.e. u ∈ D∪(D−1) plus degenerate (1) (ρ'=0,
    u ∈ D+1) and degenerate (2) (ρ'=2, u ∈ D−2).
  - The required nonvanishing of D^(3)/D^(4) and the Theorem fourthm windows hold.
- **The ρ'=1 identity** P^(4,1)_q = ½D^(3)_qT^(4)_{q+1}(s'−s), with Φ^(4)_q = 0, is exact.
- **The bounds −21/20, −1/2, −7/6, −3/5, −45/56.** Every inequality in the chains is correct:
  - −7/(2(4−27/49)) = −343/338 > −21/20.
  - (9s²−2)/(2(K_0−6/49)) ≤ 2401/4904 < 1/2 at s = 3/4 (increasing in s).
  - (7τ'²−4τ'−2)/(2(1+τ')(4τ'−1)) ≤ 49/88 < 3/5 (increasing).
  - f(3) = 45/56.
  Over u ≤ 250 the worst actual value of the N-part is −45/56 (attained when t = 3). So
  P/Φ > x−7/6 is comfortable.
- **k=12.** Lemma tri for j=4 is right, and so are the (a)/(b) formulas and the zero-set
  analysis. The combinatorial comparison with 9q+3ϱ+2 and a ∈ {0,2,6,8} is correct; I
  re-derived it by hand and checked it by machine.
- **Reduction to Conjecture rule.** G_1 is empty and G_2 = 5 mod 9; 11, 12 ≢ 0 (mod 9); for
  l ≥ 3 one needs k ≥ 21. Correct.

## What I computed (scripts in this directory; logs `*.log`)

All my computations are independent of note3/supplement: python-flint exact integer
determinants, `fractions.Fraction` rationals, single process.

| script | what | range | result |
|---|---|---|---|
| `a_theorem.py` | det H^(k)_n mod 2^61−1 and 10^9+7; compares "nonzero" with "D meets [n−2,n+k]" and with the G_l form of Conjecture rule | k=11,12, n=1..500 | no mismatch (174 resp. 178 nonsingular orders) |
| `b_W4.py` | Lemma W4: D^(4) (3 residues, polynomial and L/L′ forms), G^(4) (3 residues), σ^(4) values, 0≤σ^(4)≤1, S^(4)=0 when D^(4)=0, zero sets of D^(4), G^(4) | q ≤ 80 (n < 243), exact | all hold (up to sign as stated) |
| `c_reductions.py` | det H^(11)_n vs the three reduction formulas, plus hypothesis-free red8 form; det H^(12)_n vs the Lemma tri (j=4) formulas; ratio must be ±2^m | n = 1..240, exact | all hold |
| `d_Nformulas.py` | P^(4,μ)_q(x)/Φ^(4)_q from definitions vs the displayed N_2 (ρ'=2), N_0 (ρ'=0) formulas (μ=1) and the k=10 ones (μ=2); ρ'=1 exact identity; closed form for u=3p+2 | all u ∈ D∪(D−1), u ≤ 80 | all hold exactly |
| `e_bounds.py` | from directly computed hat quantities: signs of the three "other" terms, each claimed bound for the last term, and every auxiliary inequality used (s=1−Δ̂∈(4/7,3/4], r̂<−9/2, 1<r̂/(r̂+1)<9/7, Δ̂/\|r̂+1\|<6/49, \|Δ̂\|/(r̂+1)≤1, denominator lower bound (4τ′−1)/(1+τ′), τ′∈(4/3,3], β̂, Ŵ signs, θ̂>0, nonzero denominators) | u ∈ {3p, 3p+1 (p∈D, p≥1), 3p+2 (p∈D∪(D−1))}, u ≤ 250 | all hold |
| `f_caselists.py` | k=11 case lists (D^(4), D^(3) windows, Theorem fourthm fallback windows, u-classes incl. degenerate cases); k=12 equivalence "D meets [n−2,n+12]" ⇔ formula condition | n ≤ 300000 | no exception |
| `g_degenerate.py` | degenerate cases (1),(2) at orders 3q+1: P^(4,1)_q equals D^(3)_qh^(4)_{q+1} resp. cD^(3)_{q+1}h^(4)_q, nonzero, and the vanishing auxiliary quantities | u = 3,4,9,16,21,22,27 | all hold |
| `h_scalar.py` | the scalar inequalities (sympy) | — | as stated above |
| `i_signs32.py` | term signs of N_2, N_0 for u=3p+2 | 9 values of u | mixed signs (minor issue 1) |
