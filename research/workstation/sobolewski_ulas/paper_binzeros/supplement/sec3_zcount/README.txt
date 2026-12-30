Supplement to "How often do binary-digit Hankel determinants vanish at a root of unity?" (Y. Fu, draft 24 Dec 2026)

cnt.c      gcc -O2 -o cnt cnt.c ; ./cnt 34 > c34.txt   counts zero compositions at t=-1 (8 primes near 2^61), columns: M, z_M, cumulative
cnt.py     exact rational DFS at t=-1 (used to cross-check M<=20)
cntz.c     gcc -O2 -o cntz cntz.c ; ./cntz 30 d 22 > z{d}_30.txt   same at a primitive d-th root of unity, 22 degree-one prime ideals
dbound.py  bit bounds phi*log2(L*D') showing the residue tests are rigorous
alpha.py   python3 alpha.py c34.txt : irreducible counts i_M, root x0 of I_L(x)=1, exponent -log2 x0 (rounded down)
chkub.py   numerical checks of the exchange identity and of the primitive-part bound used in Section 3
c34.txt z3_30.txt z4_30.txt z6_30.txt   outputs
