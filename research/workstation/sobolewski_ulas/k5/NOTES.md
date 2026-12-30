# Shift 5 (b>=5) working notes — resumed 2026-12-23
Notation as note3/main.tex. m_N = leading 2x2 minor of (H^(1)_N)^{-1}; det H^(5)_{N-2} = m_N h_N.
Gram_N := quadratic forms of G_N=(H^(1)_N)^{-1} on (1,e0,e1).
- N=bq (bq or bq-1 in D): vectors x' (pos bj+b-2,-1) and x (bj+b-3,-2), zeta=-W_q^{-1}e0/c, kappa=alpha_q/c:
  G e0 = x' + kappa G1, G e1 = x + kappa G1  (b>=5 so x,x' vanish at 0,1)  => Gram rank one = phi (1,k,k)(1,k,k)^T, m_N=0.
- N=bq+1, bq-1: border lemma; m = +-kappa^2 phi_N (k_e0-k_e1)^2/s. k_e0-k_e1 = -tau (N+1) resp s*zeta_{q-1} (N-1);
  both are +-cofactor of W => +- det W^(1)_q / D_q, det W^(1)_{q-1}/D_q, nonzero by Thm shiftW.
  sign s: case bq in D: s_+=h_{bq+1}/h_{bq} ~ T ratio = c delta(r+1) <0; s_- >0 since phi_{bq-1}=0.
          case bq-1 in D (q=p+1): s_+<0 since phi_{bq+1}=0; s_- ~ c delta_p r_p/(r_p+1) >0.
  => m<0 at N≡±1.
- N=bq+2 (M=bq+1, M'=bq) and N=bq+b-2 (M=bq+b-1, M'=b(q+1)), q in D, q>=1:
  spread vector v_{bj}=-x_j, v_{bj+1}=x_j (j<=q) gives phi_N=0, psi_N=-a_q, psi'_N=a_q for bq+2<=N<=bq+b-2.
  Gram_M = phi' v v^T + eps (k1 v + t e_{e0})(..)^T, parametrize P=phi_M, D=phi_M-phi'<0, lam=kappa P-psi_M.
  m_N = -a(4DPa k^2-4Da k lam+2Dk lam^2-2Pk lam^2+a lam^2)/(DP)   [chk2.py exact]
  lam = alpha_q(1+ups)/theta_M resp (alpha_{q+1}+alpha_q ups)/theta_M (Lemma mu3); L=lam/(kP)>=c>=4.
  sufficient a > (2/3) lam; from Tset: theta_M >= tau+theta_{q+1}+c(1+2ups)alpha_q/a_q, and a_q>=alpha_{q+1}, tau>6/5.
  q=0: m_{b-2} = (b/2-6/c)/c >0.  N=2: n=0 trivial.
- orders with none of n..n+3 in D but n-1 or n+4 in D: chihat_m = e0^T (H^(3)_m)^{-1} e0, m=n+1 in {bq+2 (b>=6), b(q+1)+1, bq-3, bq+b-4 (b>=6)}
  same scheme as Prop chit with H^(3), neighbours bq+1, b(q+1), bq-2, bq+b-3. Vectors: x at (b-4,b-3); spread v; tilde-u from (Pm).
- n-2 or n+5 in D: Prop two.
TODO: write lemma texts; b=3,4.
