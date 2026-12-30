# Referee report: "The zero set of the Hankel determinants of the alternating binary sum of digits" (paper_short/main.tex, draft of 23 Dec 2026)

## Summary

The mathematics holds up. I re-derived and checked by hand, and with my own code, everything listed below.

- Theorem 3 matches SU, and Proposition 5 holds. I compared Theorem 3 (SU Thm 4.2) with the arXiv v1 text and tested it numerically for n ≤ 400. I checked the induction in Proposition 5 by hand, did the base cases symbolically, and compared the formula with direct determinants mod 2^61−1 for every 2 ≤ n ≤ 640, with random weights.
- The t = −1 specialisation is correct, and so are γ_1..γ_4, g_1..g_4 and the zero list up to 300. I compared Theorem 1 with exact integer determinants for 2 ≤ n ≤ 400.
- S(N(a,b)) = −2/3(a+1−b) holds. I checked it exactly for a ≤ 14, b ≤ 15.
- The pumping argument covers every case.
- Q_110, Q_100 and Q_1100 factor as stated. The (1100)^j11 family vanishes, including j = 0 (n = 4). I checked all four families with determinants mod p at roots of the factors.
- The census in Remark 8 is correct. My own code gave the same list of degree-≤3 factors for n ≤ 4096.
- The t = −2 description is correct for n ≤ 260.

There is one false statement: an example in §3. The serious problems are about attribution. Proposition 7 is, in substance, Corollary 5.12 of [SU], and [SU] is not cited for it. The t^j-specialisation of the run formula, which is all that Theorems 1–2 and §4 use, is already in [Sch, §6.1, eq. (43)]. The "Relation to earlier work" paragraph mentions neither fact.

My scripts are in `review/`: `common.py`, `check_runformula.py`, `base_sym.py`, `tminus1.py`, `nab.py`, `periodic.py`, `periodic_det.py`, `census.py` and `tm2.py`, with logs `runformula640.log` and `census4096.log`. I downloaded the arXiv text of [SU] to `review/su_dl/su.txt`. I ran the supplement only after finishing my own checks. Its logs agree with my results.

---

## (1) Errors (false statements)

**E1. §3, the example after the computation of S(N(a,b)).** The text says "N(1,2)=54=110110_2". This is false.
- Under the paper's own definition, N(1,2) has runs 2, 1, 2, 2 from the bottom, with the top run of ones. That gives N(1,2) = 1100100_2 = 100, and the zero is n = 101.
- 54 = 110110_2 has runs 1, 2, 1, 2 from the bottom, so it is not of the form N(a,b) at all.
- 55 is a zero of H(n,−1). It belongs to the (110)^j family of SU Cor 5.12, not to the N(a,b) family.
- The supplement itself uses n = 101 for (a,b) = (1,2) (`check_nonautomatic.log`).
- *Fix:* "N(1,2)=100=1100100_2 give the zeros 7 and 101."

**E2. §4, last paragraph: "The word u=10 gives … the zeros n−1=(10)^j of Section 3."** Section 3 never mentions (10)^j. These words are not of the form N(a,b), since all of their runs have length one. They are zeros by Theorem 1, because S = γ_1·Σ_{k<2j}(−1)^k = 0. They are also exactly the example given after SU Cor 5.12 (t = −1, p = 3, 2^m = 4, giving p_k = n_{2k+1}).
- *Fix:* "…the zeros n−1=(10)^j at t=−1, already noted after [SU, Cor. 5.12] (they also follow from Theorem 1)."

**E3. Remark on rational t: "the roots of H(n,t) … are algebraic integers of modulus less than (3+√5)/2 [Sch, Thm 1.4]".** [Sch, Thm 1.4] gives only the modulus bound. Integrality comes from monicity, [SU, Prop. 4.8(b)]. [Sch] itself cites it that way in the proof of Cor. 6.4, and [SU, §5] lists "the roots of H(n,t) are algebraic integers (Proposition 4.8)". This is a misattribution, also listed as C4.
- *Fix:* "…are algebraic integers [SU, Prop. 4.8(b)] of modulus less than (3+√5)/2 [Sch, Thm 1.4]."

**E4. Relation to earlier work: Schubr "refuted Conjectures 4.6 and 4.7".** [Sch] refutes Conjecture 4.6 and *both interval clauses* of Conjecture 4.7. It *proves* the final running-maximum assertion of 4.7, with uniqueness ([Sch], Prop. 1.3, Thm 1.4 and the abstract).
- *Fix:* "refuted Conjecture 4.6 and the monotonicity assertions of Conjecture 4.7 (while proving its maximum assertion)."

## (2) Gaps

**G1. Base cases of Proposition 5 are left to a script, yet the paper says "The proofs do not depend on computation".** The cases n = 2, 3, 4 are short and should be displayed. I verified them symbolically (`review/base_sym.py`):
- H(2) = −w0², G(2) = 2w0 − w1.
- H(3) = 2w0²w1 − w0²w2 + 2w0w1² − w1³, G(3) = (2w0 − w1)(2w1 − w2).
- H(4) = (2w1 − w2)(4w0²w1 − 2w0²w2 + 4w0w1² − w1²w2), G(4) = −(4w0 − w2)(2w1 − w2)².

In the data of Definition 4: n = 3 gives c = (−1, −1), E = (1, 1); n = 4 gives c_0 = −1, c_1 = −2, E = (1, 2), r = (2, 1). With these, the formulas can be checked by hand. ([Sch, proof of Lemma 6.2] does this for the t-specialisation.) *Fix:* display these six values in the proof.

**G2. The t = −2 case in the Remark on rational t depends on an unrefereed Lean development.** The final claim, "among rational t the zero set fails to be 2-automatic exactly for t=−1", needs Z_{−2} to be automatic. The paper takes that from the "In particular" clause of [SU, Conj. 5.7] (d = 2), which it says is "proved in [TR]". I could not verify this. Neither [SU] nor [Sch] proves it. The bibliography gives only a repository path and no theorem name.
- *Fix:* name the Lean theorem and commit. Better, either give a mathematical reference or soften the claim: "assuming the case d=2 of [SU, Conj. 5.7], formalised in [TR, theorem …]". The same applies to the introduction ("has been proved and formalised in Lean 4 [TR]"). Does that cover all d ≥ 2, or only some?

**G3. §4, Proposition 7 examples, last sentence: "These vanishings were confirmed by evaluating the determinants modulo a prime".** According to its README, `check_periodic.py` handles only words u ending in 0, and only n ≤ 260. The (1100)^j11 family is therefore not tested by the supplement, and the other families are tested only up to n ≤ 260.

I checked them myself (`review/periodic_det.py`, p = 30011 and 30013). The determinants vanish mod p at the roots of t²+2t+2 for n = 4, 13, 52, 205 and 820. Controls at n = 16 and at n+1 are nonzero. The same holds for (110)^j at n = 7, 55, 439 (t²+t+2) and for (100)^j at n = 5, 37, 293 (the cubic).
- *Fix:* extend the script, or state exactly which n were checked.

**G4. Proof of Theorem 2, the statement "L is regular".** The automaton description is correct but informal. A regular expression would settle it at once. *Fix:* give the explicit expression L = (1100)^* 1 (0011)^* (00|ε) ∪ (1100)^* 110 (1100)^* (11|ε). The first part covers b even and the second b odd.

The pumping argument itself is complete. The key points all hold:
- |xy| ≤ p < 2b − 1, so z contains the letter to the left of the unique length-one run.
- Words of L have exactly one run of length 1.
- If |y| is odd, xy²z ∉ L. Otherwise its count of leading twos is b + |y|/2 ≠ a + 1.

**G5. Check of Theorem 2, "directly from the polynomials H(n,t)" (paragraph after the proof).** The supplement (`check_nonautomatic.py`) computes these values with the SU recursion (`su.hg`), not from determinants. *Fix:* say "from the polynomials H(n,t) computed with the recursion of [SU]".

## (3) Citation and attribution problems

**C1 (major). Proposition 7 is essentially [SU, Corollary 5.12] (via [SU, Thm 5.11]), and [SU] is not cited for it.** SU Cor. 5.12 states the following. Let t ≠ 0 with t/2 not a root of unity, and let p ≥ 3 be odd with H(p,t) = 0 and 2^{m−1} < p ≤ 2^m. Then H(p_k,t) = 0 for p_k = (p−1)(2^{(k+1)m}−1)/(2^m−1)+1, that is, for p_k − 1 = u^{k+1} with u = bin(p−1), a word of length m starting with 1 and ending with 0.

By the run formula with j = 1, the hypothesis B_u(t) = 0 of Proposition 7 is equivalent to H(u+1,t) = 0. Proposition 7 is therefore the same statement with a new proof. Consequently the examples for t = (−1±√−7)/2, for the roots of t³+3t²+2t+2 and for −1±i with (1100)^j all follow from SU Cor. 5.12 plus the three facts H(7,t) = 0, H(5,t) = 0 and H(13,t) = 0. Factorising H(5,t) and H(7,t) shows these factors directly: H(5,t) = t⁴(t−2)³(t³+3t²+2t+2) and H(7,t) = −t⁹(t−2)⁵(t+1)(t²+t+2).
- *Fix:*
  - Present Proposition 7 as a reformulation, with a new proof, of [SU, Cor. 5.12].
  - Credit the t = −1 families (10)^j and (110)^j to [SU].
  - State what is new: the explicit criterion B_u, the specific t, the (1100)^j11 family (not covered by Cor. 5.12, since p = 4 is even), and the census.
  - Fix the abstract and the introduction ("we exhibit infinite periodic families") to match.

**C2 (major). The t^j-specialisation of the run formula is [Sch, §6.1, Lemma 6.2 and eq. (43)].** [Sch] defines U_1(n;t) = (−1)^n H(n,t)/g_1(n;t) and proves U_1(n;t) = Σ_{j=0}^{K} t^{K−j} 2^{ℓ_j−1}/(t^{ℓ_j} − 2^{ℓ_j}). In this sum ℓ resets to 1 on reflection and increases by 1 on halving, so ℓ_j is exactly r_{K−j}. This is the paper's identity H/G = (−1)^n Σ w_k²/u_k with w_k = t^k, term by term. [Sch] also checks the base cases n = 3, 4. The factor (t+1)(t²+t+2) for (110)^j appears in [Sch, eqs. (74) and (76)].

Theorem 1, Theorem 2 and §4 use only this specialisation. The paper says that [Sch] "does not consider" Z_{−1}, which is true. But it presents Proposition 5 as coming only from [SU] plus the trureturing record, and does not mention [Sch, §6.1]. The last sentence of the paragraph ("whose other results were obtained earlier … in [Sch]") does not cover this.
- *Fix:* add something like: "For w_j = t^j the quotient form of Proposition 5 is [Sch, Lemma 6.2 and (43)]; the product formula for G̃_w for general weights refines the qualitative [SU, Prop. 3.7]." [SU, Prop. 3.7] says G̃_w is, up to sign, a product of factors w_l − 2^{l−j} w_j. SU explicitly say an exact product formula for G̃_w "seems more tricky", so the general-weight product formula for G̃ may be a genuine contribution. It is worth saying so.

**C3. Remark on rational t: t = 0, 2 and t = 1 are in [SU].**
- [SU, §5, first bullet] states H(n,0) = 0 = H(n,2) for n ≥ 3.
- [SU, Thm 4.10] gives H(n,t) = σ t^β (2−t)^{n−2} Ĥ(n,t), where Ĥ has positive coefficients. So H(n,t) ≠ 0 for all real t > 0 with t ≠ 2, which includes t = 1. The paper's own proof for t = 1 is correct, but [SU] should be cited.
- The t = −2 description is stated verbatim as the "In particular" clause of [SU, Conj. 5.7]. The paper's paraphrase, "the case d=2", is fine.

**C4.** The citation for algebraic integrality should be [SU, Prop. 4.8(b)]. Details are under E3.

**C5. Relation to earlier work, on the root −1 of H(55,t).** The paper writes that Schubr "determines the multiplicity of the zero t=−1 of H(55,t) and along an infinite family of orders whose zero occurrence he attributes to [SU, Cor. 5.12]". This is consistent with [Sch, Thm 8.2], where p_r = (6·8^r+1)/7, so that p_r − 1 = (110)^r. The paper should then say that its own (110)^j, t = −1 family, and the zero 55 in §3, are this same SU/Sch family.

**C6. "Their Problem 6.1 asks … whether it is 2-automatic".** [SU, Problem 6.1] asks "is this set automatic?" about {n ≥ 0 : H(n,t) = 0}, under the hypothesis that some n ≥ 2 is a zero. The paraphrase is acceptable. "Automatic" is the literal wording, and the shift from n ≥ 0 to n ≥ 1 is harmless because H(0) = 1.

**C7.** Theorem 3 is recalled correctly from [SU, Thm 4.2 (vector form)]: A_w = (−1)^n u^{e}, C_w = (−1)^n w_k²/u, B_w = 2^{b} u^{2^k}. No problem there. Note that [Sch] cites the t-form [SU, Prop. 4.3].

**C8.** [TR29614], [TR] and [L4H] are unrefereed web sources (GitHub issues and repositories) and I could not check them. If they are kept, give theorem names and commit hashes.

## (4) Wording

- **W1. Intro vs §4.** The (1100)^j11 family is stated with "j ≥ 1" in the introduction and "j ≥ 0" in §4. The case j = 0 (n = 4) is a genuine zero: H(4,t) = t²(t−2)²(t²+2t+2). Use j ≥ 0 in both places, or describe the family as "all runs of length two".
- **W2. Notation clash.** n_k denotes the data of Definition 4 and also ⌈2^{k+2}/3⌉ in the Remark. Rename the latter, for example ν_k (SU's own notation is n_k).
- **W3. Pronoun for Schubr.** "he determines", "he attributes": refer to the author by name, or write "[Sch] determines …".
- **W4. Last sentence of "Relation to earlier work".** "extracted from a longer draft of the author whose other results were obtained earlier, by other methods, in [Sch]" is ambiguous: whose results? Suggestion: "This note is extracted from a longer draft by the author; the other results of that draft had been obtained earlier, by other methods, in [Sch]."
- **W5. §4, Proposition 7 examples.** "Over its least common denominator, B_u has as numerator a nonzero constant times Q_u": add "after cancelling common factors". Written over a common denominator without cancellation, the numerator carries extra factors (t−2)^i.
- **W6. Remark on rational t.** State the convention 0⁰ = 1 (w_0 = 1) for t = 0.
- **W7. Abstract.** Once C1 is addressed, "we exhibit infinite periodic families of zeros" should read something like "we make explicit periodic families of zeros (via a criterion equivalent to [SU, Cor. 5.12])".
- **W8. Remark 8.** The list "t=−1, the roots of unity ±i and (±1±√−3)/2, and …" is introduced by "with t/2 not a root of unity". That is correct, but it reads oddly next to "roots of unity". Consider "(here t itself may be a root of unity)".

## Verified without objection (for the record)

- Definition 4 holds: 2^k < n_k ≤ 2^{k+1}; type (a) holds exactly when n_k ≤ 3·2^{k−1}; E_k ≥ 1; n_0 = 2; and c_k ≠ 0, with ε = −1 exactly at n_k ∈ {2, 4}. I checked this by hand and by code for n ≤ 640.
- In the proof of Proposition 5, case (a) holds: complementation preserves runs, n+m = 2^{K+1}+1 is odd, c_K = (−1)^n and E_K = e. Case (b) holds as well:
  - u'_k = u_k on the top run, because k + r_k = K+1 there.
  - For lower runs, k + r_k ≤ K−ℓ+1 ≤ K−1.
  - c_K = 2^b and n − m = 2^K is even.
- At t = −1: 1/u_k = (−1)^k γ_{r_k}/2. The values γ_1..γ_4 = −2/3, −4/3, −8/9, −16/15 and g_1..g_4 = −2/3, −2/3, −2/9, −38/45 are correct.
- The zero list for 2 ≤ n ≤ 300 matches exact determinants.
- The run positions of N(a,b) are as stated, and S(N(a,b)) = −2/3(a+1−b).
- R_n(z) and the proof of Proposition 7 are correct, including r_{K−mL−i} = ρ_i and the geometric-sum factorisation.
- Q_110 = (t+1)(t²+t+2), Q_100 = t³+3t²+2t+2 and Q_1100 = (t²+1)(t²+2t+2), all up to constants.
- The cubic is irreducible mod 3 (it becomes t³ − t − 1 there). The argument that the product of conjugates has modulus 2 ≠ 8 is valid, and |t| = √2 for both quadratics.
- The run contribution 2(t²+2t+2)/(t(t−2)(t+2)) is correct.
- Census for n ≤ 4096: once the 2ζ factors x±2, x²+4 and x²±2x+4 are removed, the remaining factors are exactly x+1, x²+1, x²±x+1, x²+x+2, x²+2x+2 and x³+3x²+2x+2. Their zeros for the last three t are {7, 55, 439, 3511}, {4, 13, 52, 205, 820, 3277} and {5, 37, 293, 2341}.
- t = −2: the zero set equals {n ≥ 2} minus {ν_k−1, ν_k, ν_k+1} for 2 ≤ n ≤ 260, and the binary forms (10)^j11 and (10)^j110 are correct.
