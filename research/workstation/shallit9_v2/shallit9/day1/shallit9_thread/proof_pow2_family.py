f={1:1,2:2,3:1,4:3}; g={1:2,2:3,3:4,4:2}
sig={1:(1,2),2:(2,3),3:(1,4),4:(3,2)}
c={1:1,2:2,3:3,4:4}
def push(F,v): 
    o=[0]*4
    for s in range(1,5): o[F[s]-1]+=v[s-1]
    return tuple(o)
def counts(r):
    w=[2]
    for _ in range(r): w=[y for x in w for y in sig[x]]
    return tuple(w.count(s) for s in range(1,5))
res={}
for r in range(0,4):
    N=counts(r)
    nu=tuple(a-b for a,b in zip(push(f,N),push(g,N)))
    S={nu}; Ls=[]
    seen_states=[]
    for L in range(0,40):
        ok=any(sum(c[s+1]*v[s] for s in range(4))!=0 for v in S)
        Ls.append(ok)
        seen_states.append(frozenset(S))
        S={push(F,v) for v in S for F in (f,g)}
    # periodicity: find repeat
    first={}
    for L,st in enumerate(seen_states):
        if st in first:
            print('r=%d: state set at L=%d equals L=%d (period %d); all L ok on cycle: %s ; all L<40 ok: %s; |S| max %d'%(r,L,first[st],L-first[st],all(Ls[first[st]:L]),all(Ls),max(len(s) for s in seen_states)))
            break
        first[st]=L
    else: print('no repeat',r)
