exec(open('rank2.py').read().split('def run')[0])
import itertools
def triple(j,v0):
    # (D,E,F) polys over F_2 as bitmasks via A-recursion: (D,E,F)_{i+1} = A(x^{2^i})(D,E,F)_i, A(y)=[[y+1,1,0],[1,0,1],[0,y,0]] mod 2
    D,E,F=v0
    for i in range(j):
        s=1<<i
        y=lambda f: f<<s
        D,E,F = (y(D)^D^E), (D^F), y(E)
    return D,E,F
def rank_of(j,e,v0,alpha=0x1234567):
    b=1<<j; D,E,F=triple(j,v0)
    apow=[1]
    for _ in range(e+3): apow.append(gmul(apow[-1],alpha))
    rows=[]
    for ex in itertools.product(range(e+1),repeat=3):
        if sum(ex)!=e: continue
        f=1
        for g,c in zip((D,E,F),ex):
            for _ in range(c): f=pm(f,g)
        row=[0]*b; i=0
        while f:
            if f&1: row[i%b]^=apow[i//b]
            f>>=1; i+=1
        rows.append(row)
    L=len(rows); rank=0
    for c in range(b):
        piv=next((r for r in range(rank,L) if rows[r][c]),None)
        if piv is None: continue
        rows[rank],rows[piv]=rows[piv],rows[rank]
        iv=ginv(rows[rank][c]); rows[rank]=[gmul(x,iv) for x in rows[rank]]
        for r in range(L):
            if r!=rank and rows[r][c]:
                f=rows[r][c]; rr=rows[rank]; rows[r]=[x^gmul(f,y) for x,y in zip(rows[r],rr)]
        rank+=1
        if rank==L: break
    return L,rank
if __name__=='__main__':
    # sanity: v0=(1,0,1) should give min(L,b/2)
    for j in (4,5,6):
        print('v0=101',j,[rank_of(j,e,(1,0,1))[1] for e in range(1,10)])
    for j in (3,4,5,6,7):
        print('v0=100',j,[rank_of(j,e,(1,0,0)) for e in range(1,13)],flush=True)
