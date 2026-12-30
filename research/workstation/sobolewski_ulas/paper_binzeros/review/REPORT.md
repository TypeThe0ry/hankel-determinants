# Consistency read: paper_binzeros/main.tex + parts.tex (25 Dec 2026)

**Verdict: minor revision.** The mathematics is consistent across the four sections. I found no wrong cross-reference and no undefined label or citation; pdflatex ran three times with 0 undefined references, 21 pp. There are 2 assembly defects (E1, E2), 1 false sentence in the abstract (E3), 3 untruthful or incomplete meta statements (E4–E6) and a list of notation clashes (N1–N10). Line numbers below are parts.tex (P) and main.tex (M).
I checked the algebra with review/consistency_check.py, exact python-flint, random rational weights:
- Prop C:prop:run (both identities, with the c_k, E_k, u_k of Def C:def:data) for n=2..69 and 6 random n in 70..140;
- H(n,3/5)=(-1)^n G~(n,3/5) U(n,3/5);
- both cases of Thm C:thm:SU as stated, n=5..59, and 2^{K-1}<m<=2^K.
All passed: 0 failures.

## Errors, with fixes
**E1 (assembly; duplicated sentence).** P568 and P570 are the same sentence ("Only w_0,…,w_{K+1} enter…"). thmSU is cut from paper_short up to `\begin{definition}`, so the slice already contains that sentence, and build.py appends it a second time.
*Fix:* in build.py, drop the appended `"Only $w_0$…"` string (or cut thmSU at `\end{theorem}`).

**E2 (left over from the c57 sketch).** The statement of Prop C:prop:run at P587 still says "with a sign $\pm$ depending only on $n$". The displayed formulas contain no ±, because all signs are in the c_k (ε_k, (-1)^{n_k}).
*Fix:* delete the phrase. Also add paper_short's closing line "In particular $\cH_\w(n)=(-1)^n\cG_\w(n)\sum_kw_k^2/u_k$ whenever all $u_k\ne0$." Without it, the "quotient form of Proposition C:prop:run" invoked at P552 and P574 is never displayed; it appears only as the "rational form" inside the proof, at P594.

**E3 (abstract, M31, part 1).** "Schubr's conjectural description of $Z_t$ holds at $t=-1\pm i$ and at all roots of $H(n,t)$, $n\le256$, apart from …". This is false as written: the conjecture applies only to t≠0 that are neither roots of unity nor twice roots of unity. For example t=-1 is a root of H(n,t) with n≤256, and Z_{-1} is not of the form B_c (Sections 3 and 4).
*Fix:* "…and at all roots of $H(n,t)$, $n\le256$, other than $0$, roots of unity and twice roots of unity, apart from the roots of one polynomial of degree 8." Optionally add "(two polynomials for $n\le512$)". Minor: part (2) of the abstract omits the range $X\ge2^{2d}$ of Thm Z:thm:lower. Either add it or write "for large X".

**E4 (Intro M45 and "Computations" M50: which results are computer-assisted).**
- M45 says "Theorem R:thm:cert and the lower bounds for Z_ζ in Section 3 rest on computations; all other proofs do not." This is inaccurate in two ways. (a) The first part of Thm Z:thm:lower, the bound X^{1/d}/8, is proved by hand (P328–330). (b) The unlabelled Proposition at P122–124 (Schubr's conjecture for all n≤2^16) is explicitly computer-assisted (P120, "by a computer-assisted proof").
- M50 ("Apart from Theorem R:thm:cert and the computed lower bounds…") also omits that Proposition.
*Fix:* give the Proposition at P122 a label (R:prop:survey). Then write: "Theorem R:thm:cert, Proposition R:prop:survey and the exponents in the second part of Theorem Z:thm:lower rest on computations". Make the same change in M50.

**E5 (dangling pointer to the AI section).** P172 says that the t=-1+i certificate "was also confirmed by a second program in exact rational arithmetic in Q(i) (see the Use of AI tools)". The merged AI section (M53) no longer mentions this. The source note's AI section did: it was the referee's exact certificate in Q(i).
*Fix:* add to M53 "(for Section 2, an independent exact certificate for $t=-1\pm i$ in $\Q(i)$)", or replace the parenthesis at P172 with "(by a referee sub-agent; see the Use of AI tools)" and keep that clause in M53.

**E6 (AI section M53 vs paper_short's, for the imported proof of Prop C:prop:run).**
- paper_short/main.tex:199 says the note, including this proposition's text, was revised on 23 Dec with **Claude Opus 5.6 and Opus 5.5** ("the tool switches between them"), and was then read by a referee instance. M53 says that everything was "produced by Claude Opus 5.5" and names only Mythos 5.2 for the proposition. *Fix:* name Opus 5.6 (`claude-opus-5-6`) for the 23 Dec revision of the proof and of the scripts check_base_symbolic.py and check_run_formula_modp.py, and say that this proof was refereed as part of the earlier note.
- paper_short/main.tex:71 also states "I claim no priority for Proposition prop:run" and cites the trureturing issue 29614 run-length formula of 12 Nov 2026 (bibitem TR29614). The merged paper drops both. Since the proof is imported verbatim, restore one sentence after P592 and the bibitem.
- C's sources list one more corrected item, E5 of paper_c57/review/REPORT.md: an unverified "formal Lean proof" claim. "Two overstatements of novelty" is accurate for E2 and E3, so this addition is optional.

**E7 (minor, P75).** "$H(n,0)=H(n,2)=0$ for $n\ge3$ (see the Introduction)". The main Introduction does not contain this; it is in §2.1. *Fix:* "(see Section~\ref{partR}, first paragraph)".

## Notation clashes (one-line fixes)
- **N1, r_k.** In Sections 2 and 3 (P48, P214), r_k is the length of the k-th run. In Section 5 (P574–628) it is the depth at position k. The parenthesis at P574 flags the clash, but only for Section 2. *Fix:* write "of Sections~\ref{partR} and~\ref{partZ}", or better, rename the Section 5 r_k to λ_k throughout (P574, 580, 599, 603–606, 615–628).
- **N2, Z.** Z already means the integers, the zero set Z_t, and Section 3. Section 5 adds Z={k: d|r_k} (P617–625). *Fix:* rename it $D$ (or $\mathcal D$).
- **N3, Z_t has two definitions.** M36 and P353 define Z_t with n≥0; P182 defines it with n≥2. The two differ by n=1, since H(1,t)=S(0,t)=0, and the Q remark at P520 relies on 1∈Z_t. *Fix:* keep only the Intro definition, and at P182 write "$Z_t\cap\N_{\ge2}$" and define $Z_\zeta(X)$ by counting $2\le n\le X$.
- **N4, the set E.** E (P13, P182) and \mathcal E (P380, P487) denote the same set, while in Section 5, E_k are exponents. *Fix:* use E in Section 4 too, and add "(not to be confused with the exponents $E_k$ of Section 5)" at P578.
- **N5, U.** U(n,t) in Sections 2 and 3 is indexed by the order n. U(N) in Section 4 (P380) is indexed by N=n-1, so "U(n-1)" at P383 is not U(n-1,t) in the sense of Sections 2 and 3. *Fix:* at P380 add "(so $U(N)=U(N+1,\zeta)$ in the notation of Section~\ref{partR})".
- **N6, G~.** \widetilde G(n,t) (P40) and \cG_\w(n) (P552) are the same bordered determinant. *Fix:* at P552 add "for $w_j=t^j$ this is $\widetilde G(n,t)$ of Section~\ref{R:sec:run}". This is also needed for the claim at P574.
- **N7, reading direction of compositions.** Section 3 reads compositions from the bottom (P214). Section 4 (P495) reads them from the top. Section 2 accepts either, but Thm R:thm:cert's proof uses the bottom. Q:cor:other is unaffected, since c=(2) reads the same in both directions. *Fix:* at P495 add "(the reverse of the convention of Section~\ref{partZ})", or switch Section 4 to bottom reading.
- **N8, single letters reused.** b is a base in Section 4, the exponent in Thm C:thm:SU(b), and also the digits b_k in Section 5 (P561, P579, P607). m is n-1 in Sections 2, 3 and Lemma C:lem:Ad, but the reduced order in Thm C:thm:SU and the proof of Prop C. K is the top index, and an odd integer in Section 4 (P424, P480). *Fix:* rename the exponent in C:thm:SU to β, and the reduced order there to n'.
- **N9, W and w.** W_r=t^{-r}V_r in Section 2 (P130); W_r and W_i are random walks in Section 3 (P202, P287); w_i are valuations at P56; w_j are weights in Section 5. *Fix:* call the valuations at P56 ν_i.
- **N10, repeated definitions.** S, H, run and depth are defined anew in each section (P5, P178, P353, P526). This is consistent and announced at M45, so it is acceptable. If the paper is shortened, keep them only in the Intro.

## Checked and correct
- **Cross-references.**
  - Q:cor:other (P516) cites R:thm:cert, and its exceptions are accurate: two degree-8 polynomials for n≤512, one for n≤256, c=(2) for -1±i.
  - The final Q remark (P520) cites C:thm:main and TR, and "Hence $Z_{2\zeta}$" now follows correctly.
  - The Intro's dependency sentence (M45) is correct for Q.
  - Every \ref resolves; the only \cite keys used are AS, Ev, Ma, L4H, Sch, SU and TR, and all are in the bibliography. No \cite{Fu}, Sch2 or TR29614 is left over.
- **The claim at P574, checked by algebra.** u_k=t^k(t^r-2^r)/2^{r-1} with r=r_k=λ_k, so w_k^2/u_k=t^k·2^{r-1}/(t^r-2^r)=t^kγ_t(λ_k). The quotient form H/G=(-1)^nΣ_k w_k^2/u_k is therefore (-1)^n U(n,t). The sign agrees with R:thm:run, since G~=\cG_w (same columns). The product form gives G~≠0 for t∉E, since u_k≠0 there. Verified numerically.
- **Inserted proof (P593–608).**
  - It uses only C:thm:SU (a, b, e, u, w') and C:def:data (c_k, ε_k, E_k, n_k, r_k, u_k).
  - The base data for n=2,3,4 match the Definition; I recomputed c_1=-2 and G(4) by hand.
  - c_K=ε_K2^b with ε_K=1 for n≥5 is correct.
  - Case (a): n+m is odd. Case (b): n-m is even, and u'_k=u_k on the top run.
  - No dangling "thm:SU" or "def:data": both carry the C: prefix and resolve.
- **Sign and type checks.** w_k^2/u_k=(2ζ)^k/(2(ζ^{r_k}-1)) and u_k=2(2ζ)^k(ζ^{r_k}-1) (P615, P628). Level K is of type (b) iff n>3·2^{K-1}. E_k≥1 and 2^k<n_k≤2^{k+1} were checked for n<140.
- **Intro bullets and abstract parts (2)–(4)** match Thms Z:thm:upper, Z:thm:lower, Q:thm:main, Q:thm:Bc, C:thm:main and C:cor:count: the exp(-c(loglog)^2/logloglog) rate, X^{1/d}/8, the 0.8457 exponent, log X and X^{log_2ρ_{d-1}}, and α_3=0.6942. Rational roots {0,2,-1,-2} and the valuations 0, 1/2, 1 match R:thm:main and R:cor:rational. One caveat: bullet 1's "we answer the question… which algebraic integers can be roots" overstates slightly, since R gives necessary conditions only (P13: "restriction"). Suggest "give a partial answer to".
- **Schubr citations** checked against prior/schubr_zs/zs.txt: Thm 3.3 is the run formula with the same sign and G~≠0 off E; Lemma 4.1, Thm 4.3, Cor 4.4, Thm 5.1, Lemma 5.2, Thms 5.3 and 5.4, Q 6.1, Conj 6.2 and Q 6.3 are all as cited. The SU paper itself is not available locally, so I could not check SU citations.
- **Supplement.** The files named in M50 exist: cert.py, cert3.py and cert3_one.py in paper_roots/supplement; check_base_symbolic.py and check_run_formula_modp.py in paper_short/supplement; check_q61.py; check_c57.py; the C counters in paper_zcount. The merged supplement must collect them from these four or five folders. cert.py's logs (cert7.log, cert8.log) are not among the logs listed in §2.6.
- **AI section, per section.** The corrections listed for Sections 2, 3 and 4 match the source notes' AI sections. For Section 5 they match paper_c57/review/REPORT.md E1–E3. The dates, the Claude Code versions and the Mythos 5.2 attribution match paper_short.
- **Leftover phrases.** No "this note", "earlier note" or "[Fu]" remains in the body.
- **Cosmetic.** There are overfull boxes at P305–306 (Z proof, 17pt) and P594–595 (gather in Prop C proof, 26pt).
