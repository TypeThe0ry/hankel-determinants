I ran four quick calibration probes before writing (all in exact integer arithmetic): (i) parity / small-prime residue patterns of $H_n(k)$; (ii) sparsity of the 2‑D Walsh–Hadamard transform $W H_n(k) W$; (iii) suffix‑array reordering of the rows; (iv) sign‑sums grouped by the product of the diagonal letters; (v) the $2$‑kernel of $k\mapsto H_n(k)$ for fixed $n$. Outcomes: no prime divides no $H_n(k)$ universally; $W H W$ is dense and not triangular (nonzeros $219/256$ at $n=16$); suffix‑array ordering is not triangular; grouping by product leaves almost every class with nonzero sign‑sum (so no product‑preserving sign‑reversing involution); and the $2$‑kernel of $k\mapsto H_n(k)$ does **not** collapse ($127/127$ distinct at $n=5,6$). So the naive transform / automatic / involution mechanisms are out; the five proposals below are aimed at mechanisms these probes do not touch.

---

## 1. Canonical‑height dynamics on the Padé / Berlekamp–Massey state

**(2) Mechanism.** Put $F_k(x)=\sum_{j\ge0}a_{k+j}x^j$. The $[n{-}1/n]$ Padé denominator $Q_n$ is the monic orthogonal polynomial for the moment functional $L(x^j)=a_{k+j}$, and its leading coefficient is $H_n(k)/H_{n-1}(k)$ up to sign. Hence $H_n(k)\neq0$ for all $n$ iff the Padé table is *normal*, i.e. the state $(Q_n,P_n)$ never degenerates. The Padé/Berlekamp–Massey recursion is a rational self‑map; because $F$ is a component of the **4‑dimensional 2‑Mahler module**, one hopes the state is confined to a *fixed* projective space $\mathbb P^N$ ($N=3$ or $15=\dim\Lambda^\bullet$). Then $H_n(k)=0$ is exactly the condition that the orbit of a fixed algebraic point meets the resultant divisor $\Delta=\{\operatorname{Res}(Q,P)=0\}$. Northcott says an orbit is either finite (preperiodic) or has heights $\to\infty$; and the recursion is **integral** (integer coefficients), so $\operatorname{Res}(Q_n,P_n)$ is a nonzero integer whenever the orbit is off $\Delta$. Thus “hitting $\Delta$” is a *divisibility* event, not an analytic size event: one needs no lower bound on $|H_n|$ — a nonzero integer is $\ge1$. Show (a) the orbit is not preperiodic (one finite computation), and (b) the resultant is forced nonzero by the leading‑coefficient structure of the finite Mahler matrices.

**(3) Why not dead.** This is not p‑adic valuation bounding (heights live at the archimedean place / product formula, and the argument is *integrality + Northcott finiteness*, not a $v_p$ bound), not a Schur/doubling block computation, not a relation search, not the rank‑one shift $r=-A/B$. Crucially it never needs an *exponential lower bound*: the determinant is an integer, so “nonzero” is a discrete statement; heights only rule out the orbit landing on a divisor.

**(4) First computational test.** For $k=1,\dots,4$ and $n\le40$ compute $Q_n$ in exact rational arithmetic from the Hankel system, form the coefficient vector $v_n\in\mathbb Q^{n+1}$, and compute $\operatorname{rank}\{v_n:n\le40\}$ and the growth of the span dimension in $n$; simultaneously compute $\operatorname{Res}(Q_n,Q_{n-1})\in\mathbb Z$ and its factorization. **Kill:** span dimension grows with $n$ (no fixed projective state). **Confirm:** dimension stabilizes at $\le16$ and the induced map is rational of low degree.

**(5) Plausibility: 28.**

---

## 2. $x$‑adic Newton–Puiseux renormalization of the Mahler–Padé error

**(2) Mechanism.** $H_n(k)\neq0\iff$ the Padé error $E_n=Q_nF_k-P_n$ has $x$‑adic order exactly $2n$. The Mahler equation $F(x)=M(x)F(x^2)$ with $M(0)=0$ makes the usual (invertible‑$M(0)$) Padé–Mahler theory degenerate. Remedy: track the **Newton polygon** of $E_n$ under $\sigma:x\mapsto x^2$. Since $\sigma$ doubles $x$‑adic orders, the polygon of $E_n\circ\sigma$ is the dilate of that of $E_n$; self‑similarity forces the lowest edge to have integer slope $2n-1$, and the leading coefficient to be a product of the $x$‑linear parts of $M$ along the $\sigma$‑orbit. If that product is nonzero — a *finite* $4\times4$ linear condition, namely that $\mathrm{gr}(M)$ at $x=0$ is injective on the relevant quotient — then $H_n(k)\neq0$ for all $n,k$.

**(3) Why not dead.** This is the **$x$‑adic** valuation of the *error polynomial*, not a $p$‑adic valuation of $H_n$; it is not the $2\times2$ block/Schur complement (no block determinant is ever formed), not the J‑fraction, not a relation search.

**(4) First computational test.** For $n\le20$, $k\le4$, compute $E_n$ as a power series to order $4n$, then the orders of $E_n,E_n\circ\sigma,E_n\circ\sigma^2,\dots$; verify the unique lowest edge has slope $2n-1$ and that the leading coefficient factors through the $x$‑linear part of $M$. **Kill:** two monomials share the minimal order (non‑unique leading term — the “no dominant term” pathology), or the leading coefficient has no product structure. **Confirm:** unique lowest edge with an explicit product formula.

**(5) Plausibility: 22.** (The known “no dominant term” makes the unique‑edge hypothesis genuinely risky.)

---

## 3. Almost‑periodic Hankel operator and the Wiener–Hopf index

**(2) Mechanism.** The infinite Hankel matrix $(a_{i+j})$ is the matrix of a Hankel operator on $\ell^2$; $H_n(k)$ is its $k$‑shifted finite section. For an automatic sequence the symbol is nowhere continuous, but the Mahler equation supplies a **finite $4\times4$ transfer matrix** $M(x)$; its values at $2^N$‑th roots of unity encode the symbol. If $M(\zeta)$ is invertible and has no eigenvalue $1$ for $\zeta$ on the spectral circle (a *finite* symbolic $4\times4$ condition), the Hankel operator is Fredholm of index $0$, and the finite‑section determinants are nonzero for all $n$ (Widom / Böttcher–Silbermann finite‑section theorem in the almost‑periodic class).

**(3) Why not dead.** Operator theory / Fredholm index is absent from the dead list; the mechanism is *invertibility + index*, not a Lyapunov exponent or exponential lower bound.

**(4) First computational test.** Compute $\det M(\zeta)$ and $\det(M(\zeta)-I)$ for $\zeta$ ranging over $2^N$‑th roots of unity ($N\le10$); compute finite‑section determinants of the periodic approximants $\varphi^N(1)$ and check they converge to $H_n(k)$ and stay nonzero. **Kill:** some $M(\zeta)$ singular or with eigenvalue $1$ on the circle (index mechanism collapses). **Confirm:** uniform invertibility with a stable index.

**(5) Plausibility: 22.**

---

## 4. Return‑word (Lyndon) integer triangularization

**(2) Mechanism.** Overlap‑freeness plus recognizability give a *unique* decomposition of every factor into a finite set $R$ of **return words**. Build the integer change‑of‑basis $U_n$ whose columns are return‑word incidence vectors; conjecture $U_n$ is unimodular ($\det=\pm1$) and that $U_nH_nU_n^{\mathsf T}$ is upper triangular with diagonal equal to products of the **branching letters** at the LCP‑tree nodes of the factors. Then $H_n=\pm\prod(\text{diagonal})\neq0$; the $3^n$ growth matches $n$ diagonal entries each of size $\approx3$.

**(3) Why not dead.** It is not the Cartier $2\times2$ block/Schur route (no even/odd block determinant is taken); it is not “finite‑state segment invariants” (the basis vectors are *global* return words, not local state summaries); and it is not total positivity — we require only a *nonzero* diagonal, whose signs may alternate. (My probe shows the Walsh and suffix‑array bases fail, so this is the next natural basis, not a variant of them.)

**(4) First computational test.** Enumerate the return words of the substitution, build $U_n$ for $n\le12$, and for $k\le10$ check $\det U_n=\pm1$ and that $U_nH_nU_n^{\mathsf T}$ is triangular with nonzero diagonal. **Kill:** $\det U_n\neq\pm1$, or a zero on the diagonal, or non‑triangularity for $n\ge4$. **Confirm:** unimodularity plus a nonzero triangular diagonal, with the diagonal entries identifiable as branching letters.

**(5) Plausibility: 18.**

---

## 5. $q$‑MacMahon / quantum‑determinant factorization

**(2) Mechanism.** Insert the weight $q^{\operatorname{inv}(\sigma)}$ in the permutation expansion (the *quantum determinant*). For $q$‑Vandermonde‑type matrices the quantum determinant factors as a $q$‑product (q‑binomial / q‑Pochhammer), and at $q=1$ it is a product of ordinary integers. Conjecture: the $2$‑uniformity of the substitution makes $H_n(k)$ a $q$‑specialization of a MacMahon‑type product with a $q\to q^2$ symmetry, so $H_n(k)=\prod(\text{cyclotomic factors})$ at $q=1$, all nonzero.

**(3) Why not dead.** It is a *factorization/deformation* statement, not a linear relation search (bilinear/quadratic/cubic) and not p‑adic.

**(4) First computational test.** Compute the quantum determinant $Q_n(q,k)$ (inversion weighting) for $n\le6$, $k\le6$, and factor it in $\mathbb Q[q]$; check whether every irreducible factor is cyclotomic / a $q$‑integer. **Kill:** any non‑cyclotomic irreducible factor (overwhelmingly likely), which proves no $q$‑product structure exists. **Confirm:** all factors cyclotomic with an explicit product law.

**(5) Plausibility: 12.**

---

## Ranking

1. **Canonical‑height dynamics (28)** — the only proposal that converts nonvanishing into a *discrete integrality/Northcott* statement and therefore sidesteps the analytic lower‑bound dead end; its single point of failure (fixed‑dimensional Padé state) is cleanly testable.
2. **Almost‑periodic Hankel operator / index (22)** — structurally different and its symbolic $4\times4$ test is decisive.
3. **$x$‑adic Newton–Puiseux (22)** — elegant and specific to the 4‑dim Mahler module, but the “no dominant term” fact directly threatens its unique‑edge hypothesis.
4. **Return‑word triangularization (18)** — a genuinely new basis, but my Walsh/suffix probes show the matrix is hostile to obvious bases.
5. **$q$‑MacMahon (12)** — cheapest to kill and least motivated by the known data.

The calibration probes make clear why the obvious combinatorial, transform, and automaton mechanisms are already excluded; any real advance likely has to be arithmetic (height/index) rather than a hidden triangularity of the Hankel matrix itself.
