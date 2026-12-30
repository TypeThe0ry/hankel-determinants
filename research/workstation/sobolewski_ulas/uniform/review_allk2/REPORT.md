# Referee report on uniform/allk2.tex (b=3, all k): pair of level m, Lemma book, main proof, structural lemmas

Scope as assigned. I assumed Lemma borderall, Cor. borderc, Lemma Gall and Thm zeros without checking them; I ran them numerically only as a sanity check. allk2.tex was not edited.

## (a) Wrong or unjustified statements

I found no false statement. There are three places where the justification is incomplete or imprecise:

1. **Lemma phizero, the case exclusion (the bracket).** The text says that in each excluded (τ,ρ) one of D^(t)_q, D^(t)_{q+1}, D^(t+1)_q "contains the factor (G^(·)_u)^2 that G^(t)_q contains". That handles only the case where G^(t)_q vanishes through its G-factor. By Lemma Gall, G^(t)_q can also vanish through one of its D-factors, and the cited determinant does not always carry those. Example: for (1,0) the text cites D^(t)_{q+1} = (G^(s)_u)^2 D^(s+1)_u, but G^(t)_q = G^(s)_u D^(s)_u D^(s+1)_u. The factor D^(s)_u is in D^(t)_q, not in the cited one. The same happens for (1,1), where D^(s)_{u+1} is in D^(t)_{q+1}; for (2,1), where D^(s)_{u+1} is in D^(t)_q; and for (2,2), where D^(s+1)_{u+1} is in D^(t)_{q+1}.
   **Fix:** say "every factor of the Gall entry for G^(t)_q is a factor of the Wall entry of one of D^(t)_q, D^(t)_{q+1}, D^(t+1)_q", and list them. I checked all seven cases by hand and the claim is true. Numerically, each of the 481 instances with Φ=0 and d,e,D',T_0≠0 (m≤62, q≤123) has (τ,ρ) ∈ {(0,1),(2,0)}.

2. **Lemmas red7all and red8all write "±" separately for det H and for T.** The main proof needs the same sign, and the proofs only imply it (T is the coefficient of y under x↦x+y).
   **Fix:** state "with the same sign" in both lemmas, as Lemma triall does. I checked numerically that the sign is the same for every k≤62, n≤125 where the formulas apply.

3. **red8all, the parenthetical "(Powers of c checked numerically by an independent referee.)".** This is not a proof. The powers do follow from the proof sketch: (-c)^{n_2} from the class-2 block times c^p from red53/Kmu gives 2p, 2q and 2q+1. They also play no role in the theorem, because h and T share the prefactor.
   **Fix:** replace the parenthetical with that one-line derivation, or delete it.

The following points were checked and found correct:

- **pairall.** The S-version via C+yU is valid. (∗) uses only the Hankel shift relation, so it holds for C+yU, whose shift is C'+yU. The G's are unchanged because the bordered column is **1**. det(C_r+yU) = D_r + yS_r. At q=0 both sides are 0. The third identity is a correct expansion.
- **Fform.** Every division is justified (d, e ≠ 0 via Wall and jac; σ_0≠σ_1 via G^2 = de(σ_1−σ_0)). The 2×2 solve is right, and both closed forms (T_0≠0 and T_1≠0) re-derive.
- **sigvals.** Correct. 1 ≤ κ ≤ 4 gives σ ≤ 3/4.
- **residues.** I re-enumerated all nine (τ,ρ):
  - τ=1: all three ρ are excluded.
  - τ=2: ρ=0,1 are excluded; ρ=2 is a terminal case.
  - τ=0: ρ=1,2 are terminal; ρ=0 recurses.
  - The lift formulas come from Wall entries (0,0), (2,0) and (2,1) at s−1 and Gall entry (2,0).
  - The hypothesis passes down because 1+3ς' ≥ 1+σ_i'+2ς' ⇔ ς' ≥ σ_i'.
  - T^(m)_{q+i}≠0 ⇔ T^(s)_{u+i}≠0, by triall with D^(s)_u≠0.
  - u ≥ 1, so the recursion terminates.
- **posall.**
  - Case 1: the bounds ½(v+1/v)−1 ≥ 0 and 3v/2+1/(2v)−1 ≥ √3−1 hold, as does the q=0 remark.
  - Case 2: the recursions are correct: p_{b+1}=1/(4−3p_b), r_{b+1}=1/(4−r_b−2p_b), 3p_{b+1}−1=(3p_b−1)p_{b+1}, r_{b+1}−p_{b+1}=(r_b−p_b)r_{b+1}p_{b+1}, N_{b+1}=N_b·p_{b+1}/r_{b+1}<N_b.
  - Bounds: N_0 = 1/(2r_0) ≤ 2 and p_b ≤ 1/3.
  - a=0: the margin is 2−N_0 ≥ 0.
  - a≥1: the margins are 1/6 for μ=2 and 1/2 for μ=1.
- **phizero.** Apart from item 1, it is correct. In the (2,0) recursion, f(y)=3y/(1+3y) > 2/3 ⇔ y > 2/3, and the base case is (0,1), where ς = 1.

## (b) Completeness

Given the note's lemmas and the four results assigned to the other referee, I consider the proof complete. Items 1–3 are presentation fixes, not gaps in the logic.

**Lemma book (Walnut).**
- t2.txt c00–c22 match the table row for row, including the side conditions q≥1 and j≥1, the shifted arguments, and P(j,q). Each row supplies exactly the nonvanishing that its case of the main proof uses:
  - (0,0)/(0,1): D^(j)_u and h-or-T at n_0.
  - (0,2): T^(j)_{q+1} and G^(j)_q.
  - (1,0), (2,0), (2,2): the D's and h-or-T of the bracket.
  - (1,1), (1,2), (2,1): the D prefactor and P(j,q). The disjuncts of P(j,q), in order:
    - q=0 makes Φ=1.
    - ¬GG ∧ ¬DD(q,q+j+1) makes Φ≠0.
    - "exactly one of A, B": exactly one of d·h_1, c·e·h_0 is nonzero.
    - The last disjunct gives the case −dγ^2/T_0.
- Predicate encodings: Walnut's def orders free variables alphabetically, which explains $idd(p,x) etc., and the usage is consistent.
  - I wrote independent regexes for I^G, I^D, I^T, I^H, and Walnut proves them equivalent to the author's for all naturals: 7 TRUE.
  - The Walnut tables of DD, GG, TT, HH for a,b ≤ 60 agree with direct Python evaluation of the interval definitions, with 0 mismatches.
- Re-run results:
  - The author's t2.txt gives 9 TRUE.
  - My copy rv_allk2.txt, using my own predicates, also gives 9 TRUE.
  - Statements that should be FALSE do return FALSE: c11, c12 and c21 with the last disjunct of P deleted; "∀a,b ¬HH(a,b)"; (0,0) with "¬TT" in place of "in"; (2,2) with "¬TT" in place of "in"; and HH(4,13). HH(5,14) is TRUE, as it should be.

**Main proof.**
- The induction order is sound: orders ≤ q+1 < n for n ≥ 2, and the levels used are j+1 ≥ 1. Level j=0 enters only through W^(0) and H^(0)→H^(1).
- The base case n=1 is correct.
- zerohalf is used correctly both for the "if" direction and for knowing which lower h vanish.
- Every case of Lemma book is used correctly.
- h and T have the same prefactor in every case, so θ = inner/T.
- λ = 2 − (3/2)σ ≥ 1/2 and λ = 1 + ½(σ'−σ) ≥ 1/2.
- q=0 cases: n=1 is the base case. At n=2:
  - (0,2): h = −1.
  - (1,2): Φ_0 = 1, and posall Case 1 applies.
  - (2,2): h = s_3(j+1) + λ' > 0.

**triall, red7all, red8all.**
- I read Lemmas tri, red7, red8, smallred, Kmu, corner, red53 and the two steps before Lemma cycle.
- What they use:
  - the block pattern obtained from the difference formula. I re-derived it for general j: a ∈ [1,5] for 3j+1 and a ∈ [2,6] for 3j+2, with W^(j) and W^(j+1) as entries.
  - n_0 ≥ n_1 ≥ n_2.
  - invertibility of the pivot D^(j)_{n_1}, resp. the class-2 block −cW^(j+1).
  - H^(j)_p = H^(j+1)_p − 3U + cW^(j)_p.
  - Lemma tools and jac for the pair (W^(j), H^(j+1)).
  - the generic polynomial argument of Kmu, which replaces W^(j)_{q+1} and H^(j+1)_{q+1} by symmetric indeterminates.
- Kmu also uses that R = W_{(q+1)×q} is the first q columns of the symmetric W_{q+1}, which holds for every Hankel W^(j).
- Nothing in them uses j ∈ {1,2}, nor the standing assumptions b≥4, 3≤k≤b−1 or m=b−k of Section sec:small. μ=1,2 ≤ b−1 is within Kmu's range.
- For j=0, red7all and red8all are literally the original Kmu/corner setting, with Σ = H^(0).

## (c) Numeric ranges (fresh code: comp.py, verify.py, verify_chain.py, check_walnut_tables.py)

All exact, with python-flint determinants and Fraction arithmetic, b=3. W^(t)_n and H^(k)_n were computed for t,k ≤ 62 and n ≤ 125. **0 errors in every check.**

| What | Range | Checks |
|---|---|---|
| Main theorem: det H^(k)_n = 0 ⇔ HH(n,n+k) | k ≤ 40, n ≤ 90 | 3689 |
|  | k ≤ 62, n ≤ 125 (incl. k=0) | 7874 |
| θ^(k)_n > 0 whenever T^(k)_n ≠ 0 | k ≤ 62, n ≤ 125 | 3441 |
| pairall: all three identities; P checked at several x, μ=1,2 | m ≤ 62, q ≤ 123 | 7688 |
| Fform: d,e,G,D' ≠ 0; σ_0≠σ_1; both linear relations; T_i=0⇔ς=σ_i; closed form for each i with T_i≠0, μ=1,2 | m ≤ 62, q ≤ 123 | 3375 pairs with Φ≠0 |
| posall: P/Φ > 0 at all three points | same | min values 1, 1.5, 2 |
| residues: shape of (m,q) | same | 1441 Case-2 instances, chain depths a=0..3 |
| Chain quantities (p_0=0, r_0 ≥ 1/4, recursions, N_b ≤ 2 and decreasing, ς_b ≥ 2/3) | same | all hold |
| phizero: P = dh_1+ceh_0 when Φ=0 | same | 4313 |
| phizero: P = −dγ^2/T_0 ≠ 0, ς > 2/3, (τ,ρ) ∈ {(0,1),(2,0)} | same | 481; (2,0)-recursion depths 0..3 |
| sigvals | t ≤ 62, n ≤ 124 | 4326 |
| D=0 ⇒ S=0 | t ≤ 62, n ≤ 124 | all |
| zeros for D, G, T (sanity) | t,k ≤ 62, n ≤ 124 | all |
| triall exact formulas with sign (−1)^u; tri(b) | k=3j ≤ 62, n ≤ 125 | 1660; 840 |
| red7all / red8all on actual determinants: \|h\|, \|T\| equal to the formulas with the stated powers of c, and the same sign for h and T | k ≤ 62, n ≤ 125 | about 3240 instances |

Files (all in this directory):
- comp.py: data, stored at /data/scratch/review_allk2_data.pkl
- verify.py and verify_out.txt
- verify_chain.py and verify_chain_out.txt
- check_walnut_tables.py
- Walnut: rv_allk2.txt (also in "Command Files/"), walnut_rv.out, walnut_author_t2.out
