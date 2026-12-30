# Referee report: note3/sec8.tex, Section 12 (Theorem sixseven, b=3, k=6,7)

## Verdict
**Correct, with small fixable gaps.** Every formula, sign, index range and class size in Section 12 checks out by hand. All of them were also confirmed by exact computation. The case enumeration covers every order that is needed. There is one statement that is literally false, a trivial edge case at u=0 (E1 below). The other issues are reuses of Section 10 lemmas outside their stated hypotheses (b≥4, m=b-k≤b-3, μ=m), and nonvanishing or sign facts used without being cited. In every one of these the argument goes through unchanged.

## Errors (wrong as written)
E1. Line 48: "T^{(3)}_{3u}≠0 if and only if u∈D∪(D+1)" is false at u=0, because T^{(3)}_0=0 and 0∈D.
Fix: "for u≥1, T^{(3)}_{3u}≠0 if and only if u∈D∪(D+1)". Every later use has q=3u≥3, so nothing else is affected.

## Gaps (true but under-justified)
G1. Lines 72 and 103: material from Section 10 is used outside the standing hypotheses of that section (b≥4, 3≤k≤b-1, m=b-k≤b-3, μ=m, the matrices Σ and W). The pieces are the operations of Lemma smallred, the "first/second step" before Lemma cycle (with m=2 and b=3), Lemma Kmu with μ=2 and b=3, and the derivation of (Pmpos). All of these are purely algebraic, so they apply. Suggested sentence:
"These steps use only the block pattern of M_A(x), the inequalities n_2≤n_1≤n_0, the invertibility of the pivot block −cW^{(2)}_{n_1}, the relation H^{(2)}_p=H^{(3)}_p−3U+cW^{(2)}_p and (jac3). The identity of (Pmpos) is an algebraic consequence of Lemma Kmu(A) once D^{(2)}_q≠0, T^{(3)}_q≠0 and r_3≠−1, using g_3^2=δ_3Δ_3 (from (jac3)) and T^{(3)}_{q+1}=cδ_3r_3T^{(3)}_q."

G2. Line 37 (k=6) and lines 76 and 78 (k=7) use 0≤σ^{(2)}≤1 without citing it.
- Line 37: σ^{(2)}≥0 is needed for θ̂_q+(3/2)σ^{(2)}_q≠0 and for θ̂_{q+1}+(3/2)σ^{(2)}_q≠0.
- Line 76: σ^{(2)}≤1 is needed for λ≥1/2.
- Line 78: σ^{(2)}≥0 is needed for x≥1.
Fix: add "(0≤σ^{(2)}≤1 by Proposition Wt)".

G3. Lemma last3, proof line 56: "All matrices involved are invertible" covers only H^{(3)}_n and W^{(2)}_n. The proof also needs the following:
- D^{(1)}_u≠0. Without it, W^{(1)}_u is not invertible in (a), and in (b) R does not have rank u.
- D^{(1)}_{u+1}≠0 in (c).
- D_{u+1}≠0, so that N is invertible in (a) and (c).
- h_{u+1}≠0 and T_{u+1}≠0, needed to solve a=(1−tG^{(1)}_u)/θ_{u+1}=0 in (b), and a=1/θ^{(3)} in (a) and (c).

If T_{u+1}=0 in (b), t would be undetermined. Add: "and, since u+1∈D∪(D+1) and u, u+1∈D∪(D±1), also D_{u+1}, T_{u+1}, h_{u+1}, D^{(1)}_u, D^{(1)}_{u+1}≠0 (Theorem shiftW, Proposition Tset, Theorem one)".

G4. Line 26(a): "Both sides are polynomials in the entries of W^{(j)}_p and H^{(j)}_{n_0}". The left side det H^{(3j)}_n is not itself such a polynomial. What is meant is det X, and the y-coefficient of det(X+yêê^T), as polynomials in independent symmetric matrices put in place of W^{(j)}_p and H^{(j)}_{n_0}. Reword.

G5. Line 103 (Proposition q70) uses T^{(3)}_q≠0 and D^{(2)}_q≠0 without citing them (they follow from (t3) and Proposition Wt, since u∈D). Add the citation.

## Minor points
- Line 24: "x=r+r'+3j" is defined but never used; the proof uses a=r+r'. In Lemma tri the letter j is both the parameter and the column index (s_3(i+j+3j)). Use another letter for the parameter, or write the indices as (i,i').
- Notation clashes:
  - ρ: residue, and also ρ=G^{(1)}_u/D^{(1)}_u (line 87).
  - w: the valuation function, and also ω_u/T_u^2 (line 98).
  - F, E: matrices in Lemma tri, and numbers in Proposition q70.
  - e: an element of D, and also D^{(2)}_{q+1} (lines 87 and 91).
  - r: residue, and also r_u.
- Line 72: Lemma red53 states the difference formula for 1≤x'≤9. Using it for x'=10,11 is valid (3y+10 and 3y+11 cause no carry), but say so briefly.
- Line 74: the remark about q=3u∈D−3 is correct. It would read better if it also said that these q are exactly case (iii) of the k=7 proof, and that they are needed only for n=3q+2.
- Line 45: the formula for θ^{(3)}_{3u+3} is just the first formula with u+1 in place of u.
- Line 51: Lemma last3(a) also holds for u=0, so the hypothesis u≥1 is harmless but not needed.

## Hand-checked (all agree)
- Reduction, including l≥2 and k≥2b^{l−1}+3≥9.
- Lemma tri:
  - the block computation, including the operation order and the claim (F1)_i=1−[i≢0];
  - C^{-1} and det C=(−1)^p c^{2p}D^2;
  - the Schur complement H+(y+(3/c)σ)U;
  - part (b) via Lemma tools(i) and the bordered expansion.
- Lemma G2: block pattern, row and column class sizes, and the nonvanishing sets.
- k=6 needed orders: q∈D∪(D±1)∪(D−2) for n=3q and 3q+1, and q∈D∪(D−1)∪(D−2) for n=3q+2.
- (t3), including the sign ε_u=(−1)^u.
- Lemma last3(a)–(c): the solutions of Xz=ê, the kernel vector κ, adj B=ακ̂κ̂^T, and Sherman–Morrison.
- Lemma red7:
  - blocks for x'=7..11, giving M_A(1) with m=2;
  - after the two steps: K^2_{1+ς}(n_0,n_2), λ=2−(3/2)σ^{(2)}_q, P^μ→P^{(3)} with μ=2.
- k=7 needed orders: q≡1,2 (mod 3) requires u∈D∪(D−1); q=3u requires u∈D∪(D±1).
- Proposition q71: both fractions, 2−K'/2 and 2−K''/2.
- Proposition q70: Δ_3, δ_3 (including its sign), r_3, β_3, w_3, the algebra leading to F, and both sign cases.
- k=7 cases (i)–(iii): Φ^{(3)}=0, θ difference =Δ_p/2, and the degenerate reductions.

## Verified by computation
Scripts are in /data/projects/math/sobolewski_ulas/k6b3/review/. They were written from the definitions alone, using python-flint and exact arithmetic.
- `check_theorem.py 500 260` (output in out_theorem.txt). For k=6,7 and n≤500, det H^{(k)}_n≠0 exactly when [n−2,n+k] meets D: 0 mismatches. Coranks equal the distance to the nearest such order for n≤260: 0 mismatches. det H^{(7)}_1=3 and det H^{(7)}_2=−13. The runs of nonsingular orders match line 10.
- `check_lemmas.py 120 62` (output in out_lemmas.txt), **0 failures**:
  - Lemma tri, with exact signs and powers of c:
    - (a): det and 1^T adj 1 of H^{(3)} and H^{(6)};
    - (b): T=0, and |det| as stated;
    - explicit check that F H F^T = X entrywise, and det F=1 (n≤17).
    Covers n≤120.
  - Lemma G2 up to sign (q<30), and the nonvanishing set (n<90).
  - (jac3), both identities, n<60.
  - (t3), exact for u<25, together with the θ^{(3)} formulas and the nonvanishing sets. Note T^{(3)}_0=0, as in E1.
  - Lemma last3(a),(b),(c), all four inverse entries, for u∈D∪(D−1), u≤62.
  - Lemma red7: det H^{(7)}_n divided by the stated formula is ± a power of 2, for n≤120. Also P^{(3)}_q(x)=P^{(3)}_q(0)+xΦ^{(3)}_q.
  - Proposition q71, exact, for u∈D∪(D−1), u≤62. Φ^{(3)}≠0.
  - Proposition q70, exact, for u∈D, 1≤u≤62. This covers the formula F/E, F/E>0 (values range from about 0.67 to 1.97), and the intermediate quantities δ_3, r_3, β_3, w_3, σ^{(2)}_q and σ^{(2)}_{q+1}.
  - k=7 cases (i)–(iii), u≤62: P^{(3)}_{3u}(x) equals the stated nonzero value at x=1, 3/2, 2. In case (i), Φ^{(3)}=0 and the θ difference is Δ_p/2.
  - k=6 closed forms: det H^{(6)}_n divided by the formula is ± a power of 2, for n≤120.

After finishing, I compared with the author's supplement/check_shift67_b3.py, reading only the names of its checks. It covers the same items. Mine adds exact determinants rather than determinants mod a prime, the corank check, and the explicit check of the matrix X.
