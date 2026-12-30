# Referee report: Subsection "The base 4" (`ss:four5`, file `note3/sec5b4.tex`)

Scope: the new subsection, i.e. the definition of γ_q and its signs, inequality (gambig), Lemmas mult54, neigh54 and hard54, Propositions msign54 and chihat54, and Theorem fivefour. I also checked every claim that an earlier statement "holds for b=4" against the earlier proofs: Section 9 (mult5, neigh5, hard5, hat5, chihat5, fivethm), Lemma border/border2, Lemma spread, Lemma mu3, Theorem chi3, Proposition rec(0), Proposition Tset, Lemma Wgram and Lemma intervals.

## How I checked

I read every step by hand. I also wrote my own exact computations with python-flint. I wrote and ran them before I opened `supplement/check_shift5_b4.py`; `k5b34/` was not used at all.

- `sym.py` (sympy) checks three identities symbolically, starting from the entries of Q_M:
  - the formula for m̄_M in the proof of neigh54;
  - the identity for δ·m̄_M in the case γ<0;
  - the decomposition m̄_N = m⁰ + γ(χ̄_M − Δ₂²/P) of hard54, with m⁰ the right-hand side of (mN5b). This also re-derives (mN5b).
- `num.py 270` uses exact rational arithmetic for b=4 at all orders up to 257 (each item lists the exact range):
  - **γ_q:** the sign of γ_q for every q ∈ D∪(D+1) with 4q ≤ 260.
  - **mult54:** the whole 3×3 matrix Q_{4q} = φ̄ww^T + γ e₃e₃^T, and m̄_{4q} = κ²φ̄γ.
  - **(gambig):** the inequality, the exact ratio 1/(3(1+4σ_{q'})θ_{4q}), and θ_{4q} = θ_q + 3 − 2σ_q.
  - **msign54:** the sign rule for every N ∈ E with 4 ≤ N ≤ 270.
  - **neigh54:** for all M = 4q±1 ≤ 257 with 4q ≥ 8: λ>0, δ>0, λ ≥ cκP when P>0, all six entries of Q_M, the displayed formula for m̄_M, and its sign.
  - **hard54:** for N = 14, 50, 62, 194, 206, 242, 254: φ̄_N = 0, ψ̄_N = −a, ψ̄'_N = a, the decomposition, χ̄_M < 0, L ≥ 3, a > ¾λ, m⁰ > 0.
  - **chihat54:** for n = 5, 9, 17, 45, 53, 57, 65, 189, 197, 201, 209, 237, 245, 249, 257:
    - φ̂_n = 0, ψ̂_n < 0, φ̂_{n'} > 0;
    - ψ̂_{n'} = κφ̂_{n'} and χ̂_{n'} = γ + κψ̂_{n'};
    - the displayed formula for χ̂_n;
    - ψ̂_n = ψ̄_{n'+1} = −a_p and φ̂_{n'} = ψ̄²/(−χ̄);
    - −χ̄_{n'+1} = 2κa + a²θ_e and θ_e = θ_{q*} + 1;
    - γ ≤ (5/3)a², θ_{q*} > ¾, and χ̂_n < 0.
- `det.py 262` computes exact integer determinants for 1 ≤ n ≤ 262. It checks three things:
  - the vanishing pattern det H^(5)_n = 0 ⇔ D ∩ [n−2, n+5] = ∅;
  - the sign rule of Theorem fivefour, by comparing the sign of det H^(5)_n with the sign of det H^(1)_{n+2};
  - the coranks.

All checks pass, with 0 failures. Examples of values: γ₁ = 1/3, γ₃ = 1, γ₄ = γ₁₂ = −1/15, γ₁₃ = 24. The bound L ≥ c is attained: at N = 14 (q = 3), L = 3 exactly. The proof still works there, because strictness comes from a > ¾λ (a/λ = 71 at that order).

---

## (1) Errors (false statements)

**None found.** Every statement of the subsection is correct as stated, and every displayed formula and inequality is correct. The case analyses are correct and complete: residues mod 4 and mod 16, the small orders N = 4, 5 and n = 1, 5, 9, and q = 0, …, 3. These include q* ∈ {1, 3}, p = 0, and the exclusion of N = 2, 3. I compared my results with `check_shift5_b4.py` afterwards, and they agree.

---

## (2) Gaps in justifications

All of these are minor. The missing step is true in each case and is a short consequence of results already in the paper.

**G1. Proposition chihat54, the bound θ_{q*} > ¾.**
- *What is missing:* the proof cites "the formula for θ_{q*} in the proof of Lemma hard5". That formula was written in Section 9, where b ≥ 5 is assumed, and the subsection never says that it holds for b = 4. Hard54 uses the same formula, but there it is covered by "the proof of Lemma hard5 applies".
- *Why it is true:* the formula comes only from the θ_n display in the proof of Proposition Tset (b ≥ 3) and from Lemma mu3 (b ≥ 3).
- *Fix:* add "(this formula holds for b ≥ 3: it comes from the proof of Proposition Tset and Lemma mu3)". Alternatively, cite directly the inequality θ_n > τ + θ_{q+1} proved in Proposition Tset, which gives θ_{q*} > τ at once.

**G2. Proposition chihat54, the bound γ_{q*} ≤ (5/3)a².**
- *What is missing:* going from Wgram(iii) to "≤ (1/3)a²(1+2σ_p+2σ_*)" drops the term −2a_pα_p. That needs α_p ≥ 0 (Lemma Wgram(v); for p = 0, α₀ = 0). The step "≤ (5/3)a²" needs σ ≤ 1 (from (sigval), with σ₀ = 0).
- *Fix:* add "since α_p ≥ 0 (Lemma Wgram(v)) and σ ≤ 1 by (sigval)".

**G3. Proposition chihat54, θ_e = θ_{q*} + 3 − 2σ_{q*} = θ_{q*} + 1.**
- *What is missing:* no source is given for either equality.
- *Fix:* cite Proposition rec(0) for the first equality, and (sigval) for σ_{q*} = 1 (since 4 ∤ q*).

**G4. Proposition msign54, the order N = 5.**
- *What is missing:* the parenthesis "(for N=5 the proof of that lemma applies: M=N+1, P=0)" uses N in two meanings: the order 5, and the multiple of 4 in Lemma neigh54. It also does not say which steps change. The case is correct:
  - here N_lemma = 4 and q = 1;
  - s = h₅/h₄ < 0, because φ̄₅ = 0;
  - λ = −ψ̄₅ > 0 by Lemma spread(c), applied to the third form with q = 0;
  - γ₁ = 1/3 > 0, so m̄₅ < 0.
  
  The hypothesis N ≥ 8 is used in the proof of neigh54 only for p ≥ 1, in the branch where M = 4p+3 ∈ D. That branch does not occur for M = 5.
- *Fix:* write "(for N = 5 the proof of Lemma neigh54 applies with 4 and 5 in the places of N and M; here P = 0, and N ≥ 8 was used only for M = 4p+3)". Alternatively, state neigh54 for N ≥ 4 with M ≠ 3.

**G5. Lemma neigh54, "the proof of Lemma neigh5 applies without change up to and including (QM)".**
- *What is wrong:* that part of the proof of neigh5 contains the sentence "N−1 ≥ b−1 ≥ 4", which is false for b = 4.
- *Why it is harmless:* the only use of that sentence is that the smaller order is ≥ 2, so that e₀ and e₁ restrict. Here N ≥ 8, and in the N = 5 case of G4 the orders are 4 and 5.
- *Fix:* add "(the inequality N−1 ≥ 4 used there holds because N ≥ 8)".

**G6. The definition of γ_q: "γ_q = −α_{q'}²/(c(1+4σ_{q'})) < 0 by Lemma Wgram(i)".**
- *What is missing:* strict negativity needs α_{q'} ≠ 0, which is Lemma Wgram(v).
- *Fix:* write "by Lemma Wgram(i),(v)".

---

## (3) Citation problems

**C1. Proposition chihat54: "In Case 3 of the proof of Theorem chi3, with n'+1 = e−1, respectively n'+1 = e+1, …".**
- *What is wrong:* in Case 3 of chi3, the letter e denotes an element of D, and n' denotes the neighbour order that is in D∪(D+1). In chihat54, e = 4q*. In the second case this e is not in D: it is 4(q+1) = (4q+3) + 1 ∈ D+1. Moreover, the chi3 order called n' is the present e, while n' here means something else. The formula quoted is right, namely χ̄ = ψ̄(2ψ̄_{e} − ψ̄)/φ̄_{e} with ψ̄_e = κφ̄_e (Lemma mult). The pointer is confusing, though.
- *Fix:* write "In Case 3 of the proof of Theorem chi3, applied to the order n'+1, whose neighbour in D∪(D+1) there is e = 4q* (a multiple of b), it was shown …".

**C2. Proposition chihat54: "the vector for n is obtained, by Lemma spread(a), from the same vector …".**
- *What is wrong:* in the proof of Lemma hat5(d), the vector ũ is built with the construction of Lemma spread(a), ũ_{bj} = u_j. Its property is then verified for H^(3), not through Lemma spread(a). The conclusion used, ũ₀ = u₀ = ψ̄_{n'+1}, is correct. In the second case the two vectors even coincide, because n = n'+1.
- *Fix:* write "is obtained, by the construction of Lemma spread(a), from the same vector …".

**C3. Section "Computer verification": the description of `check_shift5_b4.py`.**
- *What is wrong:* it says that the lemmas and propositions are checked "at the orders up to 260". The program does not reach that:
  - its loops run over q in range(1,60), so q = 60, 61, 63, 64 are never reached. Lemma mult54, (gambig) and neigh54 are therefore checked only up to the order 237, and hard54 only for N ≤ 206;
  - Proposition chihat54 is checked only for n ≤ 200, because of the guard `if n>200: continue`.
  
  The claim "Theorem fivefour … for n < 230" is accurate.
- *Fix:* change the wording to the true ranges, or extend the loops to range(1,66) and drop the 200 guard. My own checks show that everything also holds up to 257.

**C4. Gambig (minor).**
- *What is wrong:* the proof uses φ̄_{4q} = 1/θ_{4q}, which is the statement at the beginning of Section 8 and needs 4q ∈ D∪(D+1). It also uses θ_q > 0, from Proposition Tset, which needs q ∈ D∪(D+1). Both hold, but the reader has to find them.
- *Fix:* an optional half-sentence. Also, the ratio is in fact < 1/3, so (gambig) holds with a wide margin.

---

## (4) Wording

**W1. Notation clash: γ_q (important for readability).** In Section 5, γ_n = det[A_{(n+1)×n} | 1] is the bordered determinant, and Section 1 (line 82) uses it too. Through ω_q = g_qγ_qT_q it enters υ_q, and υ_q appears in (lam5). The subsection redefines γ_q = β_q/c and then uses both in the same proofs: neigh54 cites (lam5), which contains υ_q, and hard54 uses υ_q together with γ = γ_{q*}. **Suggestion:** rename the new quantity, for example to \hat\beta_q, \varpi_q or b_q.

**W2. Notation clash: e₃.** In mult54, "e₃ = (0,0,1)^T" clashes with the unit vectors e₀, e₁, … of length N that appear in the same statement. **Suggestion:** call it f' = (0,0,1)^T, to match f = (0,1,0)^T in (QM).

**W3. Introduction of the subsection.** It says "The changes are caused by the vector x of Lemma mult5, whose entry with index 1 = b−3 is now −ζ₀". The vector y in the proof of Lemma hat5(c) changes as well: its entry with index 0 = b−4 is −ζ₀. This is used in chihat54. **Suggestion:** "… and by the vector y of the proof of Lemma hat5(c), whose entry with index 0 = b−4 is −ζ₀."

**W4. Redundant lower bounds.** "q ≥ 3" in hard54 and chihat54 is the same as q ≥ 1 for q ∈ D₄, and "N ≥ 8" in neigh54 is the same as q ≥ 2. This is correct, but a word like "(that is, q ≥ 1)" would help the reader.

**W5. Introduction of the subsection: "the statements and proofs of Lemmas hat5(a), (b) and border2 hold for b = 4".** Lemma border2 was already stated for all b ≥ 3 in Section 7, so listing it here is harmless but redundant.

**W6. Introduction of the paper (line 100): "For b=4 the explicit vector has one more nonzero entry".** Two explicit vectors change: x of mult5 and y of hat5(c). **Suggestion:** "the explicit vectors have one more nonzero entry".

**W7. AI-use statement.** It ends with "The subsection on the base 4 and the program check_shift5_b4.py were added after that reading." If this review is to be recorded, the statement needs a sentence about it.

---

## Verdict

The subsection is correct, and I found no false statement. The arguments are complete except for the small missing citations and justifications in (2) and (3). The most useful edits are:
- rename γ_q (W1);
- make the N = 5 case of msign54 explicit (G4);
- say that the θ_M formula from the proof of hard5 holds for b = 4 (G1);
- fix the verification ranges stated for `check_shift5_b4.py` (C3).

Files, all in `/data/projects/math/sobolewski_ulas/k5/review_b4/`: `sym.py`, `num.py`, `det.py` and this `REPORT.md`.
