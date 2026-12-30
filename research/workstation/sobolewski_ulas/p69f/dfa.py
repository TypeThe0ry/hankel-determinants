# infer MSB-first DFA for the zero set Z = {m : det H_{m+1}=0} from rec output; states = prefixes, equivalence via suffix tests
import sys, itertools
b=int(sys.argv[1]); fn=sys.argv[2]; L=int(sys.argv[3]) if len(sys.argv)>3 else 2
s=open(fn).read().split('\n'); S=set(s[0].split(':')[1].split())
D='0123456789'
def rep(n):
    t=''
    while n: t=D[n%b]+t; n//=b
    return t or '0'
N=max(int(w,b) for w in S)
def val(w): return int(w,b)
def zero(w): return rep(val(w)) not in S
sufs=['']+[''.join(p) for k in range(1,L+1) for p in itertools.product(D[:b],repeat=k)]
def sig(p):
    return tuple(zero(p+x) if val(p+x)<=N else None for x in sufs)
# BFS over prefixes (nonempty, no leading zero)
states={}; order=[]; trans={}
queue=[d for d in D[1:b]]
rootsig=None
def key(p):
    sg=sig(p)
    for k,(q,sq) in states.items():
        if all(a is None or c is None or a==c for a,c in zip(sg,sq)): return k
    states[len(states)]=(p,sg); return len(states)-1
start={d:key(d) for d in D[1:b]}
i=0
while i<len(states):
    p,_=states[i]
    if len(p)+L+1>len(rep(N)): break
    trans[i]={d:key(p+d) for d in D[:b]}
    i+=1
print('start',start)
for k,(p,sg) in states.items(): print(k,p,'Z' if sg[0] else '-',trans.get(k))
