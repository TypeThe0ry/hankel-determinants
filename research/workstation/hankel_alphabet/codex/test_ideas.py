# cheap falsification tests for Codex ideas 1,2,4
Q=(1<<61)-1
def wall_first_zero(a,N,I):
    # Desnanot-Jacobi mod Q; returns (i,n) of first zero with i<I, n<=N, or None
    L=I+2*N+2; r0=[1]*L; r1=[x%Q for x in a[:L]]
    for i in range(I):
        if r1[i]==0: return (i,1)
    for n in range(1,N):
        nl=L-2*(n+1)+2; r2=[0]*nl
        for i in range(nl):
            d=r0[i+2]
            if d==0: return ('div',i+2,n-1)
            x=(r1[i]*r1[i+2]-r1[i+1]**2)*pow(d,Q-2,Q)%Q
            if x==0 and i<I: return (i,n+1)
            r2[i]=x
        r0,r1=r1,r2
    return None
def lam(L):
    l=[0]*L
    for k in range(L): l[k]=(1 if (k//2)%2==0 else -1) if k%2==0 else l[(k-1)//2]
    return l
L=3300
def v2(j):
    v=0
    while j%2==0: j//=2; v+=1
    return v
g_lit=[1]+[(-1)**(j>>v2(j)) for j in range(1,L)]       # literal formula: always -1 for j>=1
g_pf=lam(L)                                            # paperfolding reading
for gname,g in (('literal',g_lit),('paperfolding',g_pf)):
    f=[(-1)**j*(11+3*g[j]) for j in range(L)]
    delta=[f[j+1]-f[j] for j in range(L-1)]
    print(gname,'f values',sorted(set(f)),'delta wall first zero (k<256,m<=32):',wall_first_zero(delta,32,256))
    for kap in (1,2,3,4,5):
        e=[]
        for j in range(L//2): s=-1 if j&1 else 1; e+=[s*kap,s*f[j]]
        print('   kappa',kap,'#values e',len(set(e)),'e wall first zero (i<128,n<=24):',wall_first_zero(e,24,128))
    with open('codex/idea_cands_%s.txt'%gname,'w') as fo:
        for kap in (1,2,3,4,5): fo.write('%s %d %s\n'%(gname,kap,' '.join(map(str,f[:3200]+[0]*(3200-len(f))))))
