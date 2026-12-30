# Q4.15: H(n,1) mod 2^m via unit formula:  G = sign * prod (2^r-1)^E  (odd),  H = (-1)^(n+1) G * sum 2^(r-1)/(2^r-1)
from fractions import Fraction as F
from closed import levels, H_closed
def Hmod(n,M):
    g=1; S=0; sg=1
    for k,r,typ,E,c in levels(n):
        if c<0: sg=-sg
        if E%2: sg=-sg
        g=g*pow(2**r-1,E,M)%M
        S=(S+2**(r-1)*pow(2**r-1,-1,M))%M
    return ((-1)**(n+1)*sg*g*S)%M
M=2**10
assert all(Hmod(n,M)==int(H_closed(n,F(1)))%M for n in range(2,400)); print('unit formula ok n<400 mod 1024')
import sys
for m in (1,2,3,4):
    M=2**m; B=16; a=[Hmod(N+1,M) if N>=1 else 0 for N in range(2**B)]
    # 2-kernel (LSB) size estimate: subsequences a(2^e N + j), compare on first 2^(B-e) terms for e<=8, prefix length 256
    seen=set()
    for e in range(0,9):
        for j in range(2**e):
            seen.add(tuple(a[(N<<e)+j] for N in range(128)))
    print('mod',M,'kernel elements seen (e<=8, prefix 128):',len(seen))
