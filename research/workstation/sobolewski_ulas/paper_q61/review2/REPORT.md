# Referee report: Section "Other values of t" (sec:other) and abstract, paper_q61/main.tex

## Verdict
The mathematics is correct. Theorem thm:Bc and Corollary cor:other hold as stated. There are no errors in the proofs. I recommend three changes:
- Corollary cor:other has an incomplete parenthetical.
- The final paragraph undersells what is settled. One of its two "open" items (t = 2ζ in bases that are not powers of 2) follows at once from Cobham's theorem plus Schubr's Theorem 5.3.
- Cobham's theorem also gives a three-line proof of Theorem thm:Bc.

Check script: `/data/projects/math/sobolewski_ulas/paper_q61/review2/check_other.py`, run with `/root/ai-env/bin/python`. It agrees with everything below.

## Checks done

1. **Description of B_c − 1.** Correct.
   - Even length r: w ends in 0, and the words are w^m.
   - Odd length r: w ends in 1, and the words are (w w̄)^m or (w w̄)^m w.
   - Both formulas [u^m] = [u](2^{Λm}−1)/(2^Λ−1) and [u^m w] = 2^{|w|}[u^m] + [w] are right. This gives α = [u]/(2^Λ−1), β = −α, and α' = 2^{|w|}α, β' = [w] − 2^{|w|}α.
   - The only exception is the single element [w] (m = 0 in the second family). So "up to finitely many elements" holds; in fact the sets are equal, not just contained.
   - The script compared this description with the definition of B_c for every m < 2^18 and c ∈ {(1),(2),(1,2),(2,1),(3),(1,3),(1,2,1),(1,1,2),(2,2),(1,1)}. All match. Examples:
     - c = (2): 3, 12, 51, 204, …; (α,β) = (4/5, −4/5) and (16/5, −1/5).
     - c = (1,2): 4, 36, 292, …; one set, (4/7, −4/7).
     - c = (1,1,2): 11, 180, 2891, …; (12/17, −12/17) and (192/17, −5/17).
2. **2-automaticity.** Correct. The language w^+ or (w w̄)^*(ε | w) without ε is regular, and translation by 1 is harmless. "[AS, Section 6.6]" for the step from 2 to 2^k is fine; Theorem 6.6.4 is more precise.
3. **Pumping step.** Correct.
   - The formulas for P and Q are right.
   - P > 0 because x v y has no leading zero: x nonempty gives [x]_b > 0, and x empty gives [v]_b > 0.
   - So z_i is strictly increasing, and only finitely many z_i fall in the finite exceptional set. Pigeonhole is fine.
   - Minor: give a reference for "b-automatic ⇔ the msd-first canonical base-b representations form a regular language" (e.g. [AS, Theorem 5.2.3]).
4. **Case q = 0.** b^{k(i'−i)} = 2^{Λ(m_{i'}−m_i)} with k(i'−i) ≥ 1, so b is a power of 2. Correct.
5. **Case q ≠ 0.** X_i, Y_i are S-units of Q for S = primes dividing 2bpaq. They are pairwise distinct because the Y_i are. Finiteness of the solutions of X + Y = 1 in S-units of Q is due to Mahler, so the citation is appropriate. The bibliographic data are correct: Math. Ann. 107 (1933), 691–730, "Zur Approximation algebraischer Zahlen. I. Über den größten Primteiler binärer Formen". Evertse, Invent. Math. 75 (1984), 561–584, which gives an explicit bound on the number of solutions, is a correct "see also".
6. **t = −1 ± i.** [Fu, Theorem thm:cert(i)] proves, for all n ≥ 2, that H(n,t) = 0 if and only if every run of n−1 has length 2. Every such n−1 has composition (2)^j with j ≥ 1, so Z_t ∩ N_{≥2} = B_{(2)} exactly. Also t ∉ E, |t| = √2, so t is neither a root of unity nor twice one. Z_t = {1} ∪ B_{(2)}, since H(0) = 1 and H(1) = S(0) = 0; this is a finite change. The claim holds.

## Points to fix

**A. Corollary cor:other parenthetical is incomplete.** It currently reads "(all of them for n ≤ 256 except the roots of one polynomial of degree 8)". [Fu, Theorem thm:cert] says something more:
- (ii) For n ≤ 256, all roots except those of t^8+2t^7+3t^6+3t^5+3t^4+3t^3+3t^2+3t+2.
- (iii) For n ≤ 512, all roots except those of that polynomial and of t^8+t^7+2t^6+t^5+2t^4+t^3+2t^2+t+2.

Suggested text: "(all of them for n ≤ 256 except the roots of one polynomial of degree 8, and for n ≤ 512 except the roots of two)". Also, "unconditionally" rests on a computer-assisted certificate in an unpublished manuscript. Say "by a computer-assisted proof in [Fu]" for t = −1 ± i as well.

**B. Final paragraph: the case t = 2ζ is not open, modulo Schubr's own input.**
- Schubr's Theorem 5.3 shows that A_d is 2-automatic. His Section 5.1 then uses the converse from the trureturing repository to get Z_{2ζ} ∩ N_{≥2} = A_d.
- If A_d were b-automatic with b not a power of 2, then b and 2 are multiplicatively independent. Cobham's theorem (A. Cobham, Math. Systems Theory 3 (1969) 186–192; [AS, Theorem 11.2.2]) would then make A_d eventually periodic, say with period p.
- But A_d contains every interval (2^l s − z_{d,l} − 1, 2^l s + z_{d,l} + 1] with l ≥ d+1 and s odd, and z_{d,l} → ∞. So every residue class mod p meets A_d in arbitrarily large elements. Eventual periodicity would therefore make A_d cofinite.
- A_d is not cofinite. Every n with n − 1 = (10)^k (all runs of length 1) lies outside A_d. By Schubr's Theorem 5.3, each word of Y contains 0^d and each word of Ȳ contains 1^d, with d ≥ 2, and 0(10)^k has no two equal adjacent letters. (The script confirms this from the interval definition for d = 2..6 and k ≤ 11.)
- Hence Z_{2ζ} is b-automatic exactly when b is a power of 2. This relies on the same converse that Schubr's Theorem 5.4(2) relies on; say so.

I recommend adding this as a short proposition or remark, and changing the final paragraph accordingly. If the author prefers not to, the paragraph should at least note that this case follows from Cobham's theorem. As written it says the case is open, which is misleading.

**C. Final paragraph: account for the trivial cases.** "This leaves …" silently uses Schubr's Theorem 5.4(2),(3). For t ∈ {0, 2}, and for every t that is not a root of any H(n,·) with n ≥ 2 (e.g. t = 1, t positive real ≠ 2, |t| ≥ 4, t not an algebraic integer), Z_t is {1} or {1} ∪ N_{≥3}. Those sets are automatic in every base. Note that t = 2 is not covered by Theorem 5.3, which assumes d ≥ 2. Cite Theorem 5.4. With B adopted, the only remaining open case is the roots t for which Conjecture 6.2 is open.

**D. (Optional, recommended) Shorter proof of Theorem thm:Bc via Cobham.**
- B_c is 2-automatic and infinite.
- Its elements grow geometrically, so it contains no infinite arithmetic progression and is not eventually periodic.
- If b is not a power of 2, then b and 2 are multiplicatively independent, and Cobham's theorem gives the result.

The present S-unit proof is correct and self-contained apart from Mahler's theorem, so it can stay. A one-line remark that Cobham gives it too would be appropriate.

## Minor
- Corollary cor:other: "t ∉ E and neither a root of unity nor twice a root of unity" is redundant, since E∖{0} is the set of twice roots of unity. Write "t ≠ 0, neither a root of unity nor twice a root of unity".
- First paragraph of sec:other: the inclusion B_c ⊂ Z_t, given one n_0 with composition c, is stated precisely in [Sch, Corollary 4.4]. Theorem 4.3 is the formula behind it. Cite both.
- "Z_t ∩ N_{≥2} is empty or equal to B_c": the conjecture is stated only for roots t. For non-roots the set is empty by definition, so this is fine, but write "(empty if t is a root of no H(n,·))".
- Abstract: "this applies unconditionally to t = −1 ± i" could add "and, by a certified computation, to all roots of H(n,·) with n ≤ 512 outside two explicit polynomials of degree 8". If B is adopted, also mention t = 2ζ.
- In the proof, "contained, up to finitely many elements, in" can become "equal, up to one element, to". Only containment is used.
