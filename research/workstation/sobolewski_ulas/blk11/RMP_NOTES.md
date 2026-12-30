# Block "11" (binary), random-matrix-product route — feasibility notes, 2026-12-24

Exact recursion (p69c/hrec.py, verified n<=200 against direct determinants):
  det H_n = detZ * det H_{n0} * det(I - C G_H),  n0=ceil(n/2), q=floor(n/2),
  C = K G_Z K, G_Z = (G_D^{-1} - 2K)^{-1} (symmetric), K=[[0,1],[1,-2]].

Structure found:
* H-step is a composition of symplectic Moebius maps on symmetric 2x2 matrices
  (chart of the Lagrangian Grassmannian LG(2,4)):
    G_new = P^T (G^{-1} - C)^{-1} P + diag(0, G_Z[0,0]),  P = [e0 | -K G_Z e0].
  (read off from the a,b,g formulas in hrec.py: b = (P^T GS P)_{01}, g - G_Z00 = w^T GS w, w = K G_Z e0.)
* Zero condition det(I - C G_H)=0 is a Schubert divisor {L : L meets L_C} in LG(2,4).
* D-states: d(2m)=p(m), d(2m+1)=d(m)-p(m) (p = parity), so D_q has the same
  even/odd block structure; G_D evolves by Moebius maps depending on the digit.
  Joint system = skew product: base D-walk, fibre Sp(4) cocycle depending on G_D.

Why the window method does not apply: there is no additive quantity; a reset of
G_H would erase all memory (the zero condition would then depend on finitely many
digits only).

What a rigorous density-zero proof would need:
 (1) i.i.d. structure: digits of random n<=X are i.i.d., but the fibre maps depend
     on the base state G_D, which is itself an unbounded (non-compact chart) walk;
 (2) a non-concentration theorem for the stationary measure of the skew product on
     proper algebraic subvarieties (Guivarc'h–Raugi / Benoist–Quint give this only
     for i.i.d. products with Zariski-dense, strongly irreducible, proximal support);
 (3) uniformity in the target divisor (L_C varies with q).
None of (1)-(3) is available off the shelf for this cocycle; (2) for cocycles over a
non-compact base is research-level.  dstate.py (q<=70) shows no exact D-reset word
(q=2^k gives G_D entries doubling, q odd ~ (3.5,0.79,0.41) only approximately).

Status: parked; no rigorous result.  Not written up.
