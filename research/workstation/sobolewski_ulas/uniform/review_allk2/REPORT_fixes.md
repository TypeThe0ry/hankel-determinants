# Referee report on the fixes in allk2.tex (third pass)

Scope: the passages changed in fixes.diff. Python checks (exact arithmetic) are in
/tmp/claude-0/-data-projects/a2eceded-f47b-555c-a70d-2cf05ec1f5d3/scratchpad/rev3/ (lib.py, t1.py, t5.py, t5b.py, t6.py).

## Summary
Items 1, 2, 3, 4, 5: OK. Item 6: one real misstatement in the (2,1) hand proof (conclusion still true, fix is local). Two minor wording gaps.

## (1) Lemma Wall, polynomial restatement — OK
The convention "X·kappa = polynomial, X·sigma_r -> X with one factor D_r replaced by S_r" is well defined (every sigma in an entry has its D as a factor of X).
It matches det(N+U)=det N + 1^T adj(N) 1, with block formulas det B=(-1)^q' D^2, 1^T adj B 1 = 2(-1)^q' D S for a square pair; the common sign is consistent.
Checked numerically: for all t<=12, 1<=n<=11 the polynomial form of the table (incl. the (D^s_q)^3+3(D^s_q)^2 S^s_q example) equals |D^{(t)}_n|, and S=D in the four G^2 entries.
Class sizes/unequal pairs re-derived: all consistent with the table.
Minor: "Consequently ... D is the entry" is really established inside the proof of Lemma Gall (induction); Wall's proof sends the reader there, so no circularity, just forward reference.

## (2) Joint induction in Lemma Gall — OK
- n=0: D=1,S=0,sigma=0. n=1: W_1=[w(t+1)], D=w(t+1)>=1, S=1, sigma=1/w in (0,1]. For n=1 all factors of the Wall entry are nonzero (G_0=D_0=1, D^{(s)}_1=w), so "D=0 iff a factor is 0" holds.
- Step n>=2: q,q+1<n (q+1<=n/3+1<n). Cases are exhaustive and correct: (a) some D-factor 0 -> every term of both expansions has a zero det B_j or adj B_j (adj B_j=0 by IH, for a pair 2DS=0 too); (b) unequal pair with G=0 -> D=S=±G^2*...=0; (c) unequal pair, G!=0, other factors !=0 -> S=D!=0, sigma=1; (d) otherwise no unequal pair, D=det N*kappa, kappa=1+sum sigma over 3 classes (pair counted twice), each sigma in [0,1] by IH, so 1<=kappa<=4, D!=0, sigma=1-1/kappa in [0,3/4].
- 1^T B^{-1} 1 = 2*1^T V^{-1} 1 for the symmetric pair block, so "twice for a pair" is right.
- Numerics: S=0 whenever D=0, 0<=sigma<=1 for all t<=12, n<=11: no violations.
Minor: lines 143 and 184 still cite Lemma~\ref{Wall} for "D=0 => S=0"; it is now proved in Lemma Gall (Wall only quotes it). Suggest changing to Lemma~\ref{Gall}.

## (3) Theorem zeros: n=1 base and l>=2 qualification — OK
- n=1: D_1=w(t+1)!=0, 1 not in any I^D_l (I^D_1 empty, I^D_l starts at L+1>=4). G_1=w(t+1)-w(t+2)=0 iff nu_3(t+1)=nu_3(t+2) iff t=0 mod 3 (checked all residues); level 1: 1, 1+t in {1} iff t=0 mod 3; 1 not in I^G_l for l>=2. Correct.
- "x in I^G -> x in I^D or x+1 in I^D" is false only for l=1 (L=1: I^D_1 empty); the qualification is correct, and in the four cases (1,0),(2,0),(1,2),(2,1) the other coordinate lies in I^D_l, forcing l>=2. Re-verified each of those four equivalences and also (1,1),(2,2),(0,*) and the G rows by hand using only the listed facts; the added "3q'+rho>=L iff q'>=L'" is correct.

## (4) Lemma phizero — OK
- P = d h1 + c e h0 when Phi=0: G=0 or D'=0, and D'=0 => S'=0 (Gall), so the last term vanishes. OK.
- With d,e,D',T0 !=0: G=0, dT1=-ceT0, T0(dh1+ceh0)=h0(dT1+ceT0)-d gamma^2=-d gamma^2. OK. gamma=c^q D'(1-(3/c) varsigma), c=2.
- The case analysis for G^{(t)}_q!=0: checked all seven excluded (tau,rho): every factor of the Gall entry for G^{(t)}_q occurs in the Wall entry of D^{(t)}_q, D^{(t)}_{q+1} or D^{(t+1)}_q (with the shifted (tau,rho) of q+1 and t+1 taken into account): (0,0) D_{q+1}; (0,2) D_q; (1,0) D_{q+1} gives G^s_u, D^{s+1}_u and D_q gives D^s_u; (1,1) D_q + D_{q+1}; (1,2),(2,1),(2,2) via D^{(t+1)}_q (+D_q or D_{q+1}); (2,0) and (0,1) are indeed not excluded. The parenthetical in the text is slightly compressed (for several cases the factors are spread over two of the three D's) but the sentence "every factor ... is a factor of the entry ... for one of" is correct as a statement about each factor.
- (0,1): varsigma=1. (2,0): reduction to (s,u) is right (G^s_u=0 since D^{s+1}_u!=0; the three D's are nonzero), f(y)=3y/(1+3y), f(1)=3/4>2/3, f(y)>2/3 iff y>2/3; recursion ends since u<q (u>=1). OK.

## (5) "same sign and power of c" in red7all / red8all — OK
Checked numerically with exact determinants (j<=3, q or p<=2), definitions as in the file (w=nu_3+1, c=2, P with the stated x and mu): for each of the six lines of red7all and red8all, det H/(c^e * D-prefactor * bracket) and T/(c^e * D-prefactor * Phi or T^{(j+1)}) equal the same sign ±1, with exponents 2q,2q,2q+1 (red7all) and 2p,2q,2q+1 (red8all) as stated; lambda, lambda', 2-(3/2)sigma and the P arguments (1+sigma/2, 2+sigma/2) all confirmed. (Cases where the T-ratio is undefined are exactly those with T=0.)

## (6) Hand proof of the P cases in Lemma book
Definitions check out: x in I^G_l iff digit_{l-1}(x)=1; I^D=I^G\{L}; I^T=I^D u {2L}; I^H=I^D\{L+1}; (F1),(F2) are correct. Hypotheses reductions (n in I^H_l iff q in I^D_{l-1} (rho<=1) / I^G_{l-1} (rho=2); (1,1): not DG(q,q+j); (1,2): not GD(q,q+j+1); (2,1): not DD(q,q+j+1)) are correct. Brute-force: P(j,q) holds for (1,1),(1,2),(2,1), all j<200, q<3000 (t6.py).

(1,1): OK (all sub-steps verified, incl. the l'=l, l'>l, l'<l splits and l=1).
(1,2): OK, with one imprecise justification. In "at l'>l, (q+j)_{[l-1]}=1 gives q+j+1 in I^D_{l'} by (F1)": F1 applied to q+j only gives q+j in I^D_{l'}. What is true and needed: q+j = 2L_l-1 mod 3^l, so adding 1 does not carry past position l-1; hence digit_{l'-1}(q+j+1)=digit_{l'-1}(q+j)=1 and digit_{l-1}(q+j+1)=2!=0, so q+j+1 in I^D_{l'} by (F1) (alternatively: q+j+1 in I^T_{l'} and q+j+1 !=2L_{l'} mod 3^{l'}). Suggest rewording to "q+j+1 has digit 2 at position l-1 and the same digit at l'-1 as q+j, hence ...".
(2,1): ERROR in one sentence (conclusion still true). In "both hold: at the level l of GG(q,q+j), q in I^D_l would force q+j = 2L_l-1 in I^D_l (l>=2), against A": q in I^D_l and q+j in I^G_l does NOT force q+j=2L_l-1. It gives q+j in I^D_l (contradicts A) or q+j = L_l. Fix: "if q in I^D_l then q+j in I^G_l\I^D_l, i.e. q+j = L_l mod 3^l, so q+j+1 in I^D_l (l>=2; for l=1 q in I^D_1 is empty), whence DD(q,q+j+1) at l, against the hypothesis." (Numerically this sub-case never occurs under the hypotheses, as it must.) The rest of (2,1) is fine: the "not both A,B fail" argument (l1=l2, l2>l1, l2<l1) is correct, as are the "q = L_l, then q+j = 2L_l-1" step and the TT/GG exclusions (l'>l via digits, F1 on q+j which has nonzero lower digits for l>=2 and digit 1 at position 0 for l=1; l''>l since q+j+1 = 2L_l).
General nit: the proofs use "Phi^{(j+1)}_q=0 iff GG or DD" which needs q>=1; say "for q>=1 (q=0 is the first disjunct of P)".

## Other
Removed X1, X2, r' from Corollary borderc: no remaining references (grep). Phi/gamma identity G*gamma/Phi = 1-(3/c)sigma re-derived from borderall.
