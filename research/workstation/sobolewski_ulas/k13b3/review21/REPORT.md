# Referee report: note3/sec8.tex, subsection "The shifts by sixteen, seventeen and eighteen"

Scope: Lemma H6, Lemma W6, Theorem sixteen (k=16,17), Theorem eighteen (k=18), including the comparison with Conjecture rule. The cited earlier results (tri, hat2, Wt, tools, rk1, G2, red7, red8, Kmu, W5, H5, sixseven, thirteen, q530, q532, intervals, zerohalf) were used as given. Numerically I re-checked only the facts from them that this subsection uses: the sign facts from q530 and the closed values from q532.

## Verdict

**Correct.** I found no false statement and no invalid step. Every formula I checked, exact signs included, agrees with my own exact computations. The points below are minor: two places where a justification is only implicit, and some wording.

## Errors (false statements, invalid steps)

None found.

## Gaps (justification missing or only implicit)

1. **Lemma H6, proof of (b), (c), reduction to the invertible case.** The proof says "we may assume that the matrices which occur are invertible". For the case N=3u+2 this needs H^{(6)}_{3u+2} (the block matrix with generic Hankel blocks) to be generically nonsingular. That does not follow from the computation itself, which only gives h^{(6)}_{3u+2} as a quotient. It does follow from Lemma tri(b) applied to the generic blocks: det = ±c^{2u} T̂_{u+1}(G^{(2)}_u)^2, and this is not identically zero. The same remark covers T̂_{u+1}≠0, which is used to get 1^T z_1=1 from a=0. *Fix:* add "(H^{(6)}_{3u+2} is generically invertible by Lemma tri(b))".
2. **Theorem sixteen, values of σ^{(5)}.** The proof says "By Lemma W5, σ^{(5)}_{3u}=1−1/M_u, σ^{(5)}_{3u+1}=1−1/M'_u, σ^{(5)}_{3u+2}=1, σ^{(5)}_{3u+3}=1−1/M_{u+1}". The statement of Lemma W5 gives only 0≤σ^{(5)}≤1. These values follow from its determinant formulas and the remark "the values of σ^{(5)} follow as there" in its proof, but they are not stated. *Fix:* add the explicit values to the statement of Lemma W5, as is done for σ^{(4)} in Lemma W4. (Checked numerically for q≤45.)

## Minor points

1. **Degenerate case (2), last sentence of the proof of Theorem sixteen.** "since 3u+6∈D is 3u+6" is garbled. It should say "since 3u+6∈D is n+6 for the order n=3u of h^{(6)}" (Theorem sixseven, k=6).
2. **Degenerate cases: at which orders.** The text does not say where each degenerate case occurs. For k=16, case (1) occurs only at the orders 3q+1 and case (2) only at the orders 3q+2. For k=17, both occur at 3q+1. At k=16, 3q+1, case (2) would make the front factor D^{(5)}_{3u} zero. The proof is still logically complete, because it shows earlier that the front factor is nonzero at every needed order, so case (2) cannot arise there. Saying it explicitly would help the reader. My case enumeration confirms this up to n<300000.
3. **Lemma W6, proof.** The clause "because det[A|1] is D^{(2)}_{q+1} times the last entry of (W^{(2)}_{q+1})^{-1}1 (Cramer's rule)" is unnecessary: det[A|1]=G^{(2)}_q by definition, since A=W^{(2)}_{(q+1)×q}. As a justification it would also fail when D^{(2)}_{q+1}=0. *Fix:* replace it with "and det[A|1]=G^{(2)}_q".
4. **Lemma W6, statement.** "Up to sign" is placed in front of the equalities D^{(6)}_{3q+1}=S^{(6)}_{3q+1} and D^{(6)}_{3q+2}=S^{(6)}_{3q+2}, which are exact. *Suggestion:* write "D^{(6)}_{3q+1}=S^{(6)}_{3q+1}=±(G^{(2)}_q)^2D^{(2)}_q". Also, the parenthetical appeal to "the checker" inside a proof could be moved to a remark. (The exact signs (−1)^q for D^{(6)}_{3q}, D^{(6)}_{3q+1} and D^{(6)}_{3q+2} are true for q≤45.)
5. **Lemma H6(a), proof.** The zero sets are argued only for T^{(6)}_{3u+1}, where T̂_{u+1}≠0 implies D^{(2)}_u≠0. The analogous step for T^{(6)}_{3u} (u∈D∪(D±1) implies that D meets [u−1,u+2]) should be added in a few words.
6. **u=3p+2 in Theorem sixteen.** Here t=σ^{(2)}_{3p+2}=1 always (Proposition Wt: residue 2=b−t+1), so the displayed fractions reduce to (9−4τ)/8 and −τ/2. The bounds over 0≤t≤1 are correct but more than is needed. Optional remark.
7. **Theorem sixteen, "small cases".** "The cases above cover u≥2" is correct only for the case ρ'=0 (the closed forms for ρ'∈{1,2} hold for all u∈D∪(D−1)∪(D−2), u≥0). A clearer wording: "for ρ'=0 the cases above need u≥2".

## What I computed

All scripts and outputs are in `/data/projects/math/sobolewski_ulas/k13b3/review21/`. I wrote everything from the definitions (`base.py`: s_3, w=1+ν_3, exact determinants with python-flint fmpz_mat, T=det(M+U)−det M, γ_n=det[H_{(n+1)×n}|1], G^{(t)}_n=det[W^{(t)}_{(n+1)×n}|1], and P^{(6,μ)}_q exactly as in Lemma red8 with (H^{(6)},W^{(5)})). Everything ran single-process with modest memory. The authors' checker was not imported or run. I read its log only at the end; it agrees with these results.

- `chk_H6_W6.py` (u, q ≤ 45, exact; **0 failures**):
  - Lemma H6(a) with exact signs (−1)^u c^{2u}: T^{(6)}_{3u}, T^{(6)}_{3u+1}, T^{(6)}_{3u+2}=0, θ^{(6)}=θ̂+3t/2>0, and both zero sets. Also the h^{(6)} formula of Lemma tri(a) with exact sign.
  - H6(b) and H6(c) with exact signs, the intermediate identity G^{(2)}_uγ^{(6)}_{3u+1}=D^{(2)}_uh^{(6)}_{3u+2}, and the Jacobi identity for H^{(6)}.
  - Lemma W6:
    - D^{(6)}_{3q}, D^{(6)}_{3q+1}, D^{(6)}_{3q+2} up to sign and with sign (−1)^q.
    - D=S at the orders 3q+1 and 3q+2.
    - |G^{(6)}_{3q}|, G^{(6)}_{3q+1}=0, |G^{(6)}_{3q+2}|.
    - σ^{(6)} values, 0≤σ^{(6)}≤1, and D=0 ⇒ S=0.
    - Zero set D^{(6)}_n≠0 ⇔ D∩[n−1,n+6]≠∅ for n≤137.
  - σ^{(5)} values 1−1/M_u, 1−1/M'_u, 1.
- `chk_P6.py` (q=3u+ρ', u≤60, so q≤182, exact rationals; **0 failures**):
  - P(x)=P(0)+xΦ.
  - ρ'=1, 2:
    - T^{(6)}_{q+1}=0 resp. T^{(6)}_q=0, and the Φ formulas.
    - Δ'=1/M'_u, resp. −1/M_{u+1}.
    - The values of ℓ (last entries of (W^{(5)}_{q+1})^{-1}1): D^{(2)}_u/G^{(2)}_u, resp. ν^{(2)}_u/M_{u+1}.
    - The ratios used: D_q/D_{q+1}=ℓ²/Δ' and G/D=Δ'/ℓ.
    - The two closed forms for μ=1,2, Φ≠0, and the lower bounds.
  - ρ'=0 (u∈D∪(D−1), u≥1):
    - θ^{(6)}_q−θ^{(6)}_{q+1}=β̂, Δ'=Δ̂/(MM'), ℓ=ν_u/M'_u, r'=M r̂/M', W'=Ŵ/M'.
    - The general formula of Theorem thirteen and the closed formula for μ=1,2.
    - Sign facts:
      - u=3p (p∈D, p≥1): r̂<−9/2, β̂<0, Ŵ>0, Δ̂>0; numerator >0 and denominator <0.
      - u=3p+1: −1<r̂<0, with r̂≥−1/3 resp. r̂≥−2/3 and s'≥2/3; β̂>0, Ŵ<0, Δ̂<0, s=1; numerator <0 and denominator >0.
      - The bound val ≥ x+θ̂_u+2μ−3−μ²/2.
    - u=3p+2:
      - All q532 values of r̂, Δ̂, β̂, Ŵ, s', s, and t=1.
      - Mr̂+M'=2a(1+t)/(1+τ'), both closed forms, and θ̂_{3p+2}≥θ_{p+1}+1/2.
- `sym_3p2.py` (sympy): symbolic identity of the two u=3p+2 closed forms from the q532 values, with general t, τ, a. Grid minima: −0.83>−1 and −2.5≥−5/2.
- `chk_degen.py`: in both degenerate cases (u≤29), P^{(6,μ)}_q(x)=D^{(5)}_{3u}h^{(6)}_{3u+1}, resp. cD^{(5)}_{3u+1}h^{(6)}_{3u}, for μ=1,2 and several x, nonzero, with G^{(1)}_u=G^{(5)}_{3u}=0.
- `chk_red.py` (n≤165, exact): all reduction formulas for k=16, 17, 18 (each of the residues 3q, 3q+1, 3q+2) agree with det H^{(k)}_n up to sign and a power of 2. For k=18 this was checked with no condition on D^{(6)}.
- `chk_thm_modp.py` (n≤450, k=16,17,18):
  - det H^{(k)}_n mod 2^61−1, 2^62−57 and 2^63−25 agree with the statements of Theorems sixteen and eighteen: predicted nonzero ⇒ nonzero mod all three primes; predicted zero ⇒ zero mod all three.
  - Each predicted set coincides with the Conjecture-rule set.
- `chk_cases.py` (n<300000):
  - Reduction for k=16, 17: "D meets [n−2,n+k]" ⇔ no G_l pair.
  - The windows: D meets [q−1,q+5], [p−1,p+5], [q,q+6], [q−1,q+6], and [m−2,m+6] for h^{(6)}.
  - Front factors nonzero.
  - Every needed P-order falls in one of the treated cases: ρ'∈{1,2} with u∈D∪(D−1)∪(D−2); ρ'=0 with u=3p or 3p+1 (p∈D, p≥1) or u=3p+2 (p∈D∪(D−1)); u≤1 checked directly; or a degenerate case at the orders noted in minor point 2.
  - Theorem eighteen: the stated set equals the complement of the G_l pairs, and the explicit residue claims in comparison cases (1) and (3) hold.
