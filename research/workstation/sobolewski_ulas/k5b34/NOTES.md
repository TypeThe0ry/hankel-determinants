# Shift 5, b=3 — state 2026-12-23

Proven pieces (not yet written): mbar_{3q} = -3k^2 phibar g - g^2 < 0 (k=alpha_q/2, g=beta_q/2).
Neighbour formula (exact, nb3.py): d*mbar_M = -k^2 lam^2 (P+d) - d g^2 + g(lam^2 + 4 d k lam - 3 P d k^2), M=3q+-1,
P=phibar_M, d=phibar_{3q}-P, lam=kP-psibar_M.  Sign of mbar_M = -sign g.
 - g<0 (3|q): easy, uses lam >= 2kP (from (lam5)): |g|(lam^2+4dk lam) > 3Pd|g|k^2.
 - g>0, P=0: lam = a_p = 2k (check), m = -k^2lam^2 - g^2 + g lam^2/d + 4 g k lam; needs 0.26 < g/k^2 < 15.7 and d<=1/2.
 - g>0, P>0 (DELICATE): families A: N=9p+2 (q=3p+1, M=3q-1), B: N=9p+7 (q=3p+2, M=3q+1), p in D.
   kappa^4 terms cancel (m/k^4 -> 0), crude bounds fail.  m = chihat_{N-1} * chibar_N with chihat = -0.3 .. -190 (fam3.py).
   Ideas: (1) exact W-data for eps t^2 (neigh5 proof: t = -v^T W_q^{-1} e0 or s' zeta_{q-1}), find identity;
   (2) reduce H^(3)_{3q} (shift b for b=3) to order-q level (H^(1)_q, W^(1)) like Lemma red, get chihat recursively.
Also needed for b=3: H^(3) route at n with n-1 or n+4 in D (hat5(c),(d) use b-4>=1 / b-3>=1, fail for b=3).
Scripts: nb3.py, big3.py, big3b.py (asymptotics), h3b.py (H3 Gram data), fam3.py.

## Serious attempt 12-23 (second session) — where it breaks
Exact rank-one form at N'=3q: lower 2x2 block of Q_{N'} is B = a[[1,1],[1,1]] + g[[0,1],[1,-1]], a = phibar k^2.
With Q_M = Q_{N'} + eps y y^T, y = (K k + t, K k) (K = k^T 1):
  mbar_M = eps a t^2 - g [3a + g + eps (K k + t)(3 K k + t)].
Family B (M = N'+1, eps = 1/s < 0, E=|eps|): using E K^2 = phibar - P, E K t = lambda, E t^2 = T = lambda^2/d:
  mbar_M / g = T - g - aT/g + 4 k lambda - 3 k^2 P      (needs > 0)
Numerically all five normalized terms are O(k^2) and the sum is O(1): e.g. A18: -0.676-0.158+1.312-0.474 = +0.004 (units k^2).
So positivity needs an exact identity among T, g, lambda, P (W-level data: t = -v^T W_q^{-1} e0, s = h_{N'+1}/h_{N'}).
Not found.  Alternative: last-digit reduction of H^(5)_{3q'} (b=3):
  blocks (r,u): s(i+j+5) = s(i'+j'+e)+f, matrix [[S1+2J,S2,S2+J],[S2,S2+J,S2+2J],[S2+J,S2+2J,S3]],
  after R2-R1, R1-R0, C1-C2, C0-C2: [[2W1-2J,-J,S2+J],[-2W1,0,J],[2W2,2W2,J-2W2]] with W1=[w(i+j+2)], W2=[w(i+j+3)], S2=H^(2)_{q'}.
  det = (base det ~ det W1 det W2 det S2) x (rank-2 correction via 1^T X^{-1} 1 Gram data). Breaks because
  W2 = [1+nu(i+j+3)] is not covered by Theorem shiftW (nonsingularity/Gram data unknown), and the other residues
  3q'+1, 3q'+2 need bordered versions.  b=3, k=5 left open.
