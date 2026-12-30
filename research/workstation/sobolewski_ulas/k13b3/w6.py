exec(open('k16a.py').read().split('bad=0')[0])
for q in range(0,40):
    D2,S2=DS('W2',q); D2v,S2v=DS('W2',q+1); G2=bord('W2',q)
    d=[DS('W6',3*q+r) for r in range(3)]; G=[bord('W6',3*q+r) for r in range(3)]
    p=[D2**3+3*S2*D2**2, G2*G2*D2, G2*G2*D2v]
    gs=[G2*D2*D2, G2*D2*D2v, G2*D2v*D2v]
    def rr(a,b_): return 'z' if (a==0 and b_==0) else (str(Q(a,b_)) if b_ else 'X')
    print(q,[rr(d[r][0],p[r]) for r in range(3)],[rr(G[r],gs[r]) for r in range(3)], [d[r][0]==d[r][1] for r in (1,2)])
