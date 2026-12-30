# Compare zeros of U(n,zeta) (exact, from depth definition) with zeros of H(n,zeta) mod two primes (hankmod.c)
import sys; sys.path.insert(0,'.')
from qz import *
for d in (2,3,4,6):
    z=zeta(d); bad=0; nz=0; ok_nonzero=0
    for line in open(f'hank_d{d}.txt'):
        n,h1,h2=map(int,line.split())
        u0=U_depth(n-1,z).iszero()
        h0=(h1==0 and h2==0)
        if u0!=h0: bad+=1; print('MISMATCH',d,n,u0,h1,h2)
        nz+=u0
    print(f'd={d}: n<=300, zeros of U: {nz}, mismatches with Hankel mod p: {bad}')
