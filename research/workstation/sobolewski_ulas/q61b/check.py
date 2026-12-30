# Numerical check of the non-automaticity argument (Schubr Q6.1), high precision
import mpmath as mp, math
mp.mp.dps=60
def U(N,t):
    s=bin(N)[2:]; K=len(s)-1; tot=mp.mpf(0)
    for i in range(K+1):          # position i = bit i
        b=s[K-i]; lam=0; j=i
        while j<=K and s[K-j]==b: lam+=1; j+=1
        tot+= t**i * 2**(lam-1)/(t**lam-2**lam)
    return tot
def V(M,t): return sum(t**j*2**(M-j-1)/(t**(M-j)-2**(M-j)) for j in range(M))
bad=0; rows=[]
for d in (2,3,4,5,6):
    z=mp.exp(2j*mp.pi/d)
    for o in (3,5,7,9,15):
        for P in (1,2):
            c=o**P; l=c.bit_length(); E=d  # E multiple of d (divisibility by K not needed for U)
            for s in (0,1):
                m=s*P
                for L in range(l+2,l+40):
                    if L%d==0: continue
                    y=int(('1'*L+'0'*L)*E,2)
                    u0=abs(U(y,z))
                    cy=c*y*2**m
                    u1=U(cy,z)
                    w=z**L
                    # predicted: zeta^m(kappa - zeta^l V_{L-l}) + V_{L+m}; check constant part by difference
                    pred_var = z**m*(-z**l*V(L-l,z)) + V(L+m,z)
                    rows.append((d,c,s,L,float(u0),complex(u1-pred_var)))
                    if u0>1e-40: bad+=1
# kappa-part should depend only on (d,c,s,L mod d)
from collections import defaultdict
grp=defaultdict(list)
for d,c,s,L,u0,k in rows: grp[(d,c,s,L%d)].append(k)
spread=max(max(abs(a-b) for a in v for b in v) for v in grp.values())
print('U(y_L) nonzero count',bad,' max spread of kappa within class',spread)
# nonvanishing of U(c y 2^m) for L large
mins=defaultdict(lambda:1e9)
for d,c,s,L,u0,k in rows: pass
zero_hits=0
for d in (2,3,4,5,6):
    zz=mp.exp(2j*mp.pi/d)
    for o in (3,5,7):
        c=o; l=c.bit_length()
        for s in (0,1):
            for L in range(l+2,l+60):
                if L%d==0: continue
                y=int(('1'*L+'0'*L)*d,2)
                if abs(U(c*y*2**s,zz))<1e-30: zero_hits+=1; print('zero',d,c,s,L)
print('exact zeros of U(c y_L 2^m) found:',zero_hits)
