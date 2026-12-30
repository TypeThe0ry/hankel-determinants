import sys
sys.argv=[sys.argv[0],'5']
exec(open('smith2.py').read().split("J=int")[0])
def sig(w):
    m={1:[1,2],2:[2,3],3:[1,4],4:[3,2]}; return [c for y in w for c in m[y]]
import itertools
for J in (5,6,7):
    w=[2]
    for _ in range(J): w=sig(w)
    p=1<<J
    cover={}
    for par in itertools.product((0,1),repeat=4):
        if len(set(par))==1: continue
        tau=[0]+[2*(c+3)+par[c] for c in range(4)]
        x=[tau[c] for c in w]
        E=smith_exps([[x[(i+j)%p] for j in range(p)] for i in range(p)])
        E2=E+[0]
        strict=[r for r in range(1,len(E)+1) if E2[r-1]>E2[r]]
        print(J,par,E,flush=True)
        for r in strict: cover.setdefault(r,[]).append(par)
    R=max(cover) if cover else 0
    print('J',J,'rings r with some class strict:',sorted(cover),' missing up to max:',[r for r in range(1,R+1) if r not in cover],flush=True)
