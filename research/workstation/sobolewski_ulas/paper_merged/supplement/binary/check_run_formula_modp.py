# Independent check of the closed form (hence of the unrolled Theorem 4.2) against direct determinants
# with random weights modulo a 61-bit prime, all n in range.
import sys, random
from flint import nmod_mat
from closed import levels
p=(1<<61)-1
def run(nlo,nhi,seed):
    random.seed(seed); bad=0
    for n in range(nlo,nhi+1):
        K=(n-1).bit_length()-1
        w=[random.randrange(1,p) for _ in range(2*K+6)]
        s=[0]*(2*n)
        for m in range(1,2*n): s[m]=(s[m>>1]+ (w[(m&-m).bit_length()-1] if False else 0))%p
        # digit sum weighted: s(m)=sum eps_j w_j
        for m in range(1,2*n):
            s[m]=(s[m&(m-1)]+w[(m&-m).bit_length()-1])%p
        H=nmod_mat(n,n,[s[i+j] for i in range(n) for j in range(n)],p)
        G=nmod_mat(n,n,[(s[i+j+1]-s[i+j])%p if j<n-1 else 1 for i in range(n) for j in range(n)],p)
        dh=int(H.det()); dg=int(G.det())
        g=1; R=0; inv2=pow(2,-1,p)
        for k,r,typ,E,c in levels(n):
            u=(w[k+r]-pow(2,r,p)*w[k])*pow(inv2,r-1,p)%p
            cc=(c.numerator*pow(c.denominator,-1,p))%p
            g=g*cc%p*pow(u,E,p)%p; R=(R+w[k]*w[k]%p*pow(u,-1,p))%p
        h=(g*R*(1 if n%2==0 else p-1))%p
        if dg!=g or dh!=h: bad+=1; print('MISMATCH',n)
    print(nlo,nhi,'mismatches',bad)
run(int(sys.argv[1]),int(sys.argv[2]),int(sys.argv[3]))
