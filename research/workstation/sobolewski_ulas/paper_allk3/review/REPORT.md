# Referee report: "The singular Hankel matrices of the shifted ternary sum of digits" (paper_allk3/main.tex, 24 Dec 2026 draft)

Scope, as requested: Section 2 (Lemmas rk1, tools, pair, identities (1)-(2)); Section 5 (Lemma ops, Lemma Kmu,
Proposition levels at levels 3j, 3j+1, 3j+2, all j>=0); the proof of Lemma Wall; Lemma book (hand proof of all
nine rows, j=0 included); the proof of Theorem 1.1 (k=0 included, theta^{(0)}_1=0 exception); self-containedness;
logical order; the prose sections ("What was known", "Generalisations", Section 8, "Use of AI tools").
I also re-read Section 3 (zerohalf), Section 6 and the parts of Section 4 that the new proofs depend on.

Every step in scope was checked by hand. Independent exact computations (my own code, python-flint, nothing
reused from the supplement) are in
/tmp/claude-0/-data-projects/a2eceded-f47b-555c-a70d-2cf05ec1f5d3/scratchpad/rev4/ :

| script | what it checks | range | result |
|---|---|---|---|
| t_tools.py | Lemma 2.2(i),(iii) (incl. Desnanot–Jacobi form), Lemma 2.3 (pair), random integer matrices | 300 random trials | 0 bad |
| t_ops.py | Lemma 5.1: F H F^T equals X_tau entry by entry | k<40, n<40 | 0 bad |
| t_kmu.py | Lemma 5.2 (A) and (B), exact rationals, mu=1,2, t in {0,1,5/2,-7/3} | j<=8, q<=10 | 0 bad |
| t_levels.py | Prop 5.3 (a) exact incl. eps=(-1)^q and c-powers; (b),(c) exact c-powers and same sign in h and T | j<=8, q<=10 (775 identities) | 0 bad |
| t_border.py | (2) for W and H, Lemma 4.3 (all three), second identity of Lemma 6.1 | t,k<25, n<28; m<25, q<27 | 0 bad |
| t_pair.py / t_pair2.py | Lemma 6.1 third identity, Lemma 6.2 (both linear equations, T_i=0 iff vs=sigma_i, closed form for each i with T_i!=0), Lemma 6.3, Lemma 6.4 (residue classes in Case 2), Prop 6.5 (P/Phi>0 at the three (mu,x)), Lemma 6.6 (incl. vs != 2/3), D=0 => S=0 | m<=40, q<=41 (930 pairs with Phi!=0, 750 with Phi=0) | 0 bad |
| t_zeros.py | Theorem 4.5 for D, G | t<40, n<60 | 0 bad |
| t_main.py | Theorem 1.1, T-zero set, and induction claim (ii) theta>0 when T!=0 (exact) | k<=60, n<=70 (4269 pairs) | 0 bad; min theta = 1 |
| t_book.py | Lemma 7.1, all nine rows, brute force on residues | j,q<300 (462062 cases) | 0 bad |
| t_baseb.py | the three identities of Lemma 4.3 with 3->b, c=b-1, exact (no "up to sign") | b=3,4,5,7; k,n<20 | 0 bad |

## (1) False statements or invalid steps

No false mathematical statement and no invalid step was found in the results or proofs. One sentence of prose is false:

**F1. Section 6, first paragraph (and, more loosely, the "Method" paragraph of Section 1).** "By Proposition 5.3,
h^{(3j+1)} and h^{(3j+2)} at the orders 3q+1, 3q+2 are multiples of P^{(j+1,mu)}_q(x), and the corresponding T are
the same multiples of Phi^{(j+1)}_q." This is false for h^{(3j+2)}_{3q+2}: by Prop 5.3(c), third line, it is
c^{2q+1}D'_qD_{q+1}(h^{(m)}_{q+1}+lambda' T^{(m)}_{q+1}), a bracket of the h+lambda T type, and its T is a multiple of
T^{(m)}_{q+1}, not of Phi. The proof of Theorem 1.1 treats (2,2) correctly as a bracket case, so nothing downstream
is affected.
*Fix:* "h^{(3j+1)} at the orders 3q+1, 3q+2 and h^{(3j+2)} at the order 3q+1 are multiples of P^{(j+1,mu)}_q(x) ..."
In the Method paragraph, likewise say "the determinants of H^{(3j+1)} at the orders 3q+1, 3q+2 and of H^{(3j+2)} at
3q+1".

## (2) Gaps (all small; none affects a statement)

**G1. Proof of Theorem 1.1, case Phi^{(j+1)}_q=0 in rows (1,1),(1,2),(2,1).** The text says "P(j,q) says that exactly
one of dh_1, ceh_0 is not zero, or that d,e,h_0,h_1,T_0,T_1,D^{(j+1)}_q != 0". P(j,q) has four disjuncts; the first
(q=0) is excluded by the parenthesis, but the second, (not GG(q,q+j)) and (not DD(q,q+j+1)), is not mentioned.
It cannot hold here because it gives G^{(j)}_q != 0 and D^{(j+1)}_q != 0, hence Phi != 0 (Corollary 4.4,
Theorem 4.5). *Fix:* add this sentence. Also say explicitly that A <=> d h_1 != 0 and B <=> e h_0 != 0. This
uses d=0 <=> DD(q,q+j) (Theorem 4.5, q>=1) and h_1=0 <=> HH(q+1,q+j+2) ((i) at order q+1<n with level j+1>=1,
plus Prop 3.1), and similarly for e and h_0.

**G2. Proof of Theorem 1.1, bullet (1,0),(2,0),(2,2).** "The same as for (0,0)" hides two small points, which should
be stated: (a) at level m=j+1>=1 the exception (n0,j)=(1,0) cannot occur, so (ii) applies without exception;
(b) the orders used (q resp. q+1) are < n. Both are immediate.

**G3. Prop 5.3(c), proof.** "Lemma 2.2(i) and Lemma 2.1 give ... E = ê^T adj(M(x)) ê". Two facts are used: E does not
depend on x, and det M(x) is affine in x with slope E. Both concern the rank-one matrix êê^T, not U, so Lemma 2.1 as
stated (with U) does not literally apply. *Fix:* cite Lemma 2.2(ii) twice. Applied to A+(x+x')êê^T, it gives the
analogue of the second claim of Lemma 2.1.

**G4. Lemma 4.1 (Wall), statement.** "sigma^{(t)}_n = 1-1/kappa if D^{(t)}_n != 0" needs every D-factor of the entry to
be nonzero. That D^{(t)}_n != 0 forces this uses "D=0 => S=0" from Lemma 4.2, and the polynomial
D^2D'+2DSD'+D^2S' is nonzero when only D'=0 if S'!=0. The parenthesis "(By Lemma 4.2: ...)" covers it, and there is
no circularity: Lemma 4.2's proof redoes the block expansion and uses only the proof of Lemma 4.1, never this
sentence of its statement. Still, say "(by Lemma 4.2, D^{(t)}_n != 0 implies that the factors are nonzero)" at
that sentence, so the forward dependence is explicit.

## (3) Minor issues

1. Section 1, "What was known": "the present paper is self-contained, apart from the results of Section 3, whose proof
   we include for completeness". This contradicts itself: if the proof is included, there is no exception.
   Say "self-contained; Section 3 repeats, for b=3, the proof of [F3, Theorem 1.8]".
2. Section 1, "What was known": "... for all k<b, and for 5<=k<=18 and b=3, each shift by its own argument". The case
   k<b is one uniform argument in [F3] (Theorem smallk). Move "each shift by its own argument" so that it applies only
   to the list of single shifts. The rest of the paragraph matches [F3] (Theorem 1.8 = zerohalf; conjecture proved
   for k<=4 all b, k=5 b>=4, k<b, k<=18 for b=3) and [F2] (k=0, in the equivalent form D ∪ (D+1) ∪ (D+2)). The
   claim "for b=3 the conjecture was open for every k>=19" is accurate.
3. "Generalisations" vs Section 8. Section 1 says the three identities of Lemma 4.3 were checked with exact
   determinants for b=4,5,7. The supplement program check_identities_base_b.py checks only the first two, and only
   up to sign (it compares absolute values), for k>=1. The claim itself is true: my t_baseb.py checks all three
   exactly for b=3,4,5,7 with k,n<20. Either extend the supplement script (exact, include Phi, include k=0) or write
   "the first two" in Section 1. The Section 8 bullet should also say "up to sign" if the script is kept as it is.
4. Notation clashes: in the proof of Lemma 4.3 "S" is a list of columns while S^{(t)}_n is the adjugate sum. In the
   proof of Lemma 5.2(A) "e=e_q" while P uses e=D^{(m-1)}_{q+1}; there the text writes D_{q+1} explicitly, but rename
   the unit vector. "epsilon" has three meanings (Lemma 4.3 proof, Theorem 4.5 proof, Prop 5.3).
5. The tag (∗) is used twice, for (stepB) in Section 3 and in the proof of Lemma 4.3, and Lemma 6.1 refers to
   "(∗) of the proof of Lemma 4.3". main.log has "destination with the same identifier (name{equation.3}) ...
   duplicate ignored", so a hyperlink jumps to the wrong place. Use distinct tags.
6. Cross-reference loop of notation: Section 5 says "we use the abbreviations of Section 6" and then defines them;
   Section 6 says "we keep the notation of Section 5". Drop "of Section 6" in Section 5.
7. Lemma 2.3: the symmetry of V is not used; R can be any (p+1)×p matrix. Harmless.
8. Proof of Lemma 7.1, (F2): "x in I^T <=> x-1 in I^G" needs x>=1. All uses have x>=1; say so.
9. Section 8, Walnut paragraph: "t2.txt states the nine rows of Lemma 7.1 for j>=1 in the rows with tau=0" reads
   oddly. Suggest: "t2.txt states the nine rows (c00–c22), with j>=1 in the three rows with tau=0; t6.txt states these
   three rows for j=0 (z00–z02)". Also, "the descriptions of I^D, I^T, I^H through I^G are those used in the proof of
   Lemma 7.1" is not literal. Walnut uses x∈I^G ∧ x−1∈I^G, etc., while the proof uses I^G\{L}, I^D∪{2L},
   I^D\{L+1}. They are equivalent (that is (F2)), so say "equivalent to those used".
   I read book.txt, t2, t3, t5, t6 and their outputs: 12 TRUE for the rows, 19 TRUE in t5 (18 recursions + T<->G),
   and the control in t3 gives FALSE as stated. The encodings match the definitions, and the q>=1 guards in
   c00/c10/c20/z00/z01 match the remark after Lemma 7.1.
10. "Use of AI tools": the counts attributed to earlier referee instances agree with the reports in
    uniform/review_allk, review_border, review_allk2. The sentence "The present text, in particular Sections 5 and 7 in
    their present form and the inclusion of k=0, has not yet been read by a separate instance" must be updated after
    this report. I cannot verify the Claude Code version number or the model name given for the fourth instance.
11. Section 8, "Proofs by hand: Every statement of this paper has a proof written out in the text": true for the
    mathematical statements. The base-b claim in "Generalisations" rests on "by the same proofs" and a computation;
    it is outside the results proper, so this is acceptable as written.

## What was verified in detail (no issue found)

- **Section 2.** (1): s_3(z+1)=s_3(z)+3-c w(z+1) gives H^{(k)}=H^{(k+1)}-3U+cW^{(k)}. Lemma 2.1, both parts.
  Lemma 2.2(i) (Schur complement), (ii), (iii): the identification 1^T adj(M) e = det[M'|1] uses the symmetry of
  adj(M). The Desnanot–Jacobi bookkeeping is correct: the two off-diagonal minors are det[M'|1] and its transpose,
  det B=-1^T adj(M)1. (2) for W and H, including n=0. Lemma 2.3: the sign (-1)^{p+1} of the Laplace expansion and
  the B' formulas.
- **Lemma 4.1, proof.** The nonzero blocks are r+r'=2-tau (W^{(s)}) and r+r'=5-tau (W^{(s+1)}); the list of blocks;
  the class sizes; the three unequal pairs; all nine entries and the common sign (-1)^q of det N and 1^T adj(N) 1
  in the kappa entries; the unequal-pair case (exactly one unequal pair, only its term survives). Lemma 4.2's proof
  does not use the statement of Lemma 4.1 beyond its block decomposition, so the joint induction is not circular.
- **Lemma 5.1.** Double differences Δ(a)-Δ(a-1) with 2<=a<=6; the three explicit X_tau. Also checked entrywise by
  computer.
- **Lemma 5.2.** The Schur complement in (A): R W_q^{-1} 1 = 1-g e, R W_q^{-1} R^T = W_{q+1}-δ ee^T, λ, the 2×2
  determinant identity det(I+X)=1+tr X+det X with det Γ = h_1T_0, D_q g^2 = S_{q+1}-D_{q+1}σ. The reduction to
  c^q P. The genericity argument is valid: only symmetry and (2) are used. (B). The q=0 case agrees (s_3(j)+t).
- **Prop 5.3.** (a): C^{-1}, the Schur complement H+(y+3σ/c)U, det C=(-1)^q c^{2q}D_q^2; the ρ=2 case via Lemma 2.2(i)
  with det C=0 and the ±c^{2q}G_q^2 Laplace split. (b): the reordering, the Schur complement of -cW_{n1}, the
  identification with K^2_{1+y+σ/c}(n_0,n_2), the sizes, λ=2-3σ/2, the c-powers. (c): the rank-one coupling of
  class 2, the slope argument giving M(2+σ'/2+y), the sizes and λ, λ', the c-powers. The θ^{(3j)} formula.
  "Same sign in h and T" holds because T is the y-coefficient.
- **Section 6** (re-read because the theorem depends on it): Lemma 6.1 (the Plücker relation holds for any Hankel
  C, hence for C+yU), Lemma 6.2, Lemma 6.3, Lemma 6.4 (all nine (τ,ρ) cases; the lift maps; propagation of T_i!=0
  and of the hypothesis), Prop 6.5 (both cases; the algebra v+1/v, 3v/2+1/(2v); the recursions for p_b, r_b, N_b;
  N_0<=2; the bounds 1/6 and 1/2 for a>=1), Lemma 6.6 (the exclusion of seven (τ,ρ) classes, and the induction
  f(y)=3y/(1+3y) > 2/3).
- **Lemma 7.1.** All nine rows. (F0)–(F3). The table of hypotheses. Every sub-argument of (1,1), (1,2), (2,1),
  including the digit/carry arguments, the levels l'<l, l'=l, l'>l, and the l=1 subcases. The j=0 rows are covered,
  because the proof never uses j>=1.
- **Proof of Theorem 1.1.** Base n=1; the exception (n_0,j)=(1,0), which occurs only at n=3, k=0, where
  θ^{(0)}_1+3σ^{(0)}_1/2=3/2. Orders used are < n in every case. Posall's hypothesis is (ii) at orders <=q+1<n and
  levels 1..j+1. The bracket cases, λ>=1/2. The final deduction of (ii) from not TT. Logical order: Theorem 4.5
  and Prop 3.1 are proved independently of the induction. Lemma 4.2 does not use Lemma 4.1's statement. Prop 6.5 is
  used only with hypotheses supplied by the induction at smaller orders. So there is no circularity.
- **Self-containedness.** Every \ref resolves (label sec:tools is unused). No proof cites [F2] or [F3]. Section 3
  reproduces [F3, Theorem 1.8] (b=3) in full; I re-checked it.

## (4) Verdict

The argument is correct. I found no false mathematical statement and no invalid step. There is one false sentence
of prose (F1, about which cases are P-multiples). There are four small gaps (G1–G4), each closed by one or two
sentences, and a list of presentation issues. The supplement claim about the base-b identities is narrower than
the text says, but the claim itself is true. All new parts are correct as written, after the fixes above:
Section 2, Lemma 5.1, Lemma 5.2, Prop 5.3 at levels 3j, 3j+1, 3j+2 for all j>=0, the proof of Lemma 4.1, the hand
proof of Lemma 7.1, and the proof of Theorem 1.1 with k=0. They agree with exact computation over the ranges
in the table. Recommendation: accept after minor revision. Update the AI-use paragraph to record this reading.
