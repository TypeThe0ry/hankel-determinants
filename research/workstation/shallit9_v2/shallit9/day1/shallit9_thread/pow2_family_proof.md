# H_{2^j}(2^j) != 0 for all j >= 0  (Shallit Problem 9, power-of-two window family)

Notation: a = fixed point of sigma (1->12,2->23,3->14,4->32), a_0=1; f(s)=first letter of sigma(s): f=(1,2,1,3), g(s)=second letter: g=(2,3,4,2); so a_{2t}=f(a_t), a_{2t+1}=g(a_t). c=(1,2,3,4), n=2^j, k=2^j.

1. Window. h_m=a_{2^j+m}. For m<2^j, a_{2^j+m}=sigma^j(a_1)_m=sigma^j(2)_m and a_{2^{j+1}+m}=sigma^j(a_2)_m=sigma^j(2)_m. So h_{m+n}=h_m (0<=m<n): the n x n Hankel matrix (h_{p+q}) is the reverse circulant of w=(h_0..h_{n-1}). Hence H = +-prod_{omega^n=1} w(omega), w(x)=sum_{m<n} c_{h_m} x^m. Group conjugates: H = +- prod_{i=0}^{j} Norm_{Q(zeta_{2^i})/Q} w(zeta_{2^i}). Need w(zeta_{2^i}) != 0, 0<=i<=j.
2. i=0: w(1)=sum of weights >0.
3. i>=1: zeta=zeta_{2^i} has basis zeta^m (m<2^{i-1}) over Q and zeta^{2^{i-1}}=-1, zeta^{2^i}=1. So w(zeta)=sum_{m<2^{i-1}} d_m zeta^m, d_m=sum_{t'<2^{j-i+1}} (-1)^{t'} h_{m+2^{i-1}t'}. w(zeta)=0 iff all d_m=0.
4. h_{m+2^{i-1}t'}=a_{2^{i-1}t+m}, t=2^{j-i+1}+t'. With L=i-1 bits of m, a_{2^{L}t+m}=h_m(a_t) where h_m is the composition of f/g along the bits of m. Splitting t by parity: d_m=sum_{u in [2^r,2^{r+1})} [c(h_m f a_u)-c(h_m g a_u)], r=j-i>=0, and a_u over that range is the word sigma^r(2). So d_m = c . (h_m)_* nu_r with nu_r = f_*N_r - g_*N_r, N_r = letter-count vector of sigma^r(2).
5. N_r=(M^T)^r e_2, char poly of M is x^3(x-2), so N_r=2^{r-3}N_3 for r>=3 (N_3=(2,3,2,1)); only r=0,1,2,3 are needed (up to the positive scale 2^{r-3}).
6. (h)_* never increases L1 norm of integer vectors, so the set S_L={h_*nu : h in {f,g}^L} lives in a finite set; S_{L+1}={f_*v,g_*v}. Computation (proof_pow2_family.py): for each r in 0..3, S_L stabilizes (S_6=S_5 for r=0,1; S_10=S_9 for r=2; S_5=S_4 for r=3) and every S_L (all L, including the stable one) contains a vector v with c.v != 0. Hence for every i>=1, j>=i some d_m != 0, so w(zeta_{2^i}) != 0.
Therefore H_{2^j}(2^j) != 0 for every j. (Sanity: the same procedure for c=(1,2,-1,3) finds the zero at i=1 (alternating sum) for r=3, matching the exact zero H_16(16)=0; for c=(1,-3,2,3) the zero at n=8 comes from i=0, w(1)=0.)
Scope: only the near-square windows u a u (k=2^j, n=2^j); not a proof of the full problem.

## Addendum: the other u a u windows (and H_{2^j}(2^j+1))
A scan (k<20000, n=8,16,32) shows the only u a u windows with n=2^j (j>=3) are the factors starting at k=2^j (period word w=sigma^j(2)) and at k=2^j+1 (period word = cyclic left rotation of w); every other occurrence (k=120,200,328,...) is the same factor, hence the same determinant.
Proof for k=2^j+1: h'_m=a_{2^j+1+m}; h'_{m+n}=h'_m for m<=n-2 by the same identity, and h'_{n-1}=a_{2^{j+1}}=a_{2^j}=h_0 (both equal sigma^j(2)_0), so the period word is (h_1,...,h_{n-1},h_0). Its transform is w'^(omega)=omega^{-1} w^(omega), so |w'^(omega)|=|w^(omega)|; nonvanishing and the factorisation are identical. Hence H_{2^j}(2^j+1) != 0 as well (|H| equal).

## Aligned blocks of odd length m (exploration, not a proof)
For W=sigma^j(v), v a factor of length m, circulant det C(W)=prod_{omega^n=1} W^(omega)!=0 iff gcd(W(x),x^n-1)=1. Exact check (flint fmpz_poly gcd), c=(1,2,3,4), all factors v:
m=5 (28 factors, j<=8), m=7 (42 factors, j<=8): no zero. m=3: zeros for v=314 (j=1,4,7) and v=321 (j=2,8), i.e. periodic in j (e.g. sigma(314)=141232, w(x)=1+4x+x^2+2x^3+3x^4+2x^5 vanishes at primitive 6th roots of unity). m=9, 15: several zeros. So det C != 0 is false for some 3*2^j blocks; the family is not uniform.
