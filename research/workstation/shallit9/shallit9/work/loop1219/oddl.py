from flint import nmod_poly
from flint import fmpz
isprime=lambda n: fmpz(n).is_prime()
def sig(w):
    m={1:[1,2],2:[2,3],3:[1,4],4:[3,2]}; return [c for y in w for c in m[y]]
VJ={7:9,8:19,9:37,10:73}
w=[2]
for j in range(1,11):
    w=sig(w)
    if j not in VJ: continue
    p=1<<j; v=VJ[j]; hit={}
    l=1; cnt=0
    while cnt<400:
        l+=p
        if not isprime(l): continue
        cnt+=1
        U=nmod_poly(w,l); Z=nmod_poly([l-1]+[0]*(p-1)+[1],l)
        d=U.gcd(Z).degree()
        if 1<=d<=v and d not in hit: hit[d]=l
    print('j',j,'v_j',v,'radii r<=v_j realised as exact mod-l window radius (l = 1 mod p, first 400 primes):',sorted(hit.items()))
