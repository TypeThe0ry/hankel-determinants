# Referee 2: zero sets {n : f | H(n,t)} directly from the Hankel determinants (no run formula),
# by evaluating H(n,a) mod p at roots a of f mod p, for two primes.  H(n,a) != 0 mod p proves f does not divide H(n,.);
# H(n,a) = 0 mod p for two independent primes is (strong, non-rigorous) evidence that f | H(n,.).
# Compares with the prediction "composition of n-1 (bottom-first) is c^j".
import sys, flint, pickle, sympy

def comp_bottom(m):
    b = bin(m)[2:][::-1]; out = []; i = 0
    while i < len(b):
        j = i
        while j < len(b) and b[j] == b[i]: j += 1
        out.append(j - i); i = j
    return tuple(out)

def is_power(w, c):
    k = len(c); return len(w) % k == 0 and w == c * (len(w)//k)

def roots_mod(fco, p):
    P = flint.nmod_poly(list(fco), p)
    if P.degree() != len(fco)-1: return []
    if P.gcd(P.derivative()).degree() > 0: return []
    return [int(r) for r, e in P.roots()]

def find_primes(fco, how_many=2, start=(1 << 61)):
    out = []; p = start
    while len(out) < how_many:
        p = int(sympy.nextprime(p))
        rs = roots_mod(fco, p)
        if rs: out.append((p, rs[0]))
        p += 1
    return out

def zero_set(fco, N, primes):
    res = {}
    for p, a in primes:
        # S(v,a) mod p
        S = [0]*(2*N)
        pw = [1]
        for _ in range(12): pw.append(pw[-1]*a % p)
        for v in range(1, 2*N):
            s = 0; j = 0; x = v
            while x:
                if x & 1: s += pw[j]
                x >>= 1; j += 1
            S[v] = s % p
        for n in range(2, N+1):
            M = flint.nmod_mat(n, n, [S[i+j] for i in range(n) for j in range(n)], p)
            res.setdefault(n, []).append(int(M.det()) == 0)
    return res

if __name__ == '__main__':
    fco = tuple(int(x) for x in sys.argv[1].split(','))   # ascending coefficients
    c = tuple(int(x) for x in sys.argv[2].split(','))     # bottom-first composition
    N = int(sys.argv[3])
    pr = find_primes(fco)
    zs = zero_set(fco, N, pr)
    bad = []; zeros = []
    for n in range(2, N+1):
        z = zs[n]
        if z[0] != z[1]: bad.append((n, 'primes disagree', z))
        pred = is_power(comp_bottom(n-1), c)
        if z[0]: zeros.append(n)
        if z[0] != pred: bad.append((n, 'pred', pred, 'got', z))
    print('f', fco, 'c', c, 'N', N, 'primes', [p for p, a in pr])
    print('zeros', zeros)
    print('mismatches', bad if bad else 'none')
