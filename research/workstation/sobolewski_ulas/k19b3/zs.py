import os; os.chdir('../note3/supplement'); exec(open('check_shift1315_b3.py').read().split('UM=27')[0])
F['H3']=lambda i,j:s(i+j+3); F['W3']=lambda i,j:w(i+j+4); F['W7']=lambda i,j:w(i+j+8)
def Phit(u):
    d,S=DS('W2',u); e,eS=DS('W2',u+1); hA,TA=DS('H3',u+1); hB,TB=DS('H3',u)
    return d*TA+c*e*TB
def desc(f,N):
    Z=[u for u in range(N) if f(u)!=0]
    best=[]
    import itertools
    shifts=range(-3,4)
    for r in range(1,4):
        for comb in itertools.combinations(shifts,r):
            if all((f(u)!=0)==any(inD(u+a) for a in comb) for u in range(1,N)): best.append(comb)
    return best[:3]
N=60
print('Phit nonzero iff u+a in D for a in', desc(Phit,N))
print('D3', desc(lambda u:DS('W3',u)[0],N)); print('G3', desc(lambda u:bord('W3',u),N)); print('T3', desc(lambda u:DS('H3',u)[1],N))
print('G2', desc(lambda u:bord('W2',u),N)); print('D2', desc(lambda u:DS('W2',u)[0],N))
for q in range(0,25):
    D2,S2=DS('W2',q); D2v,S2v=DS('W2',q+1); G2=bord('W2',q); D3,S3=DS('W3',q); D3v,S3v=DS('W3',q+1); G3=bord('W3',q)
    d=[DS('W7',3*q+r) for r in range(3)]; G=[bord('W7',3*q+r) for r in range(3)]
    ok=[up2(d[0][0],D2*D2*D3+D2*D2*(2*Q(S2,D2) if D2 else 0)*D3+D2*D2*S3) if D2 else d[0][0]==0,
        up2(d[1][0],G2*G2*D3) if G2*D3 else d[1][0]==0, d[1][0]==d[1][1],
        up2(G[0],G2*D2*D3) if G2*D2*D3 else G[0]==0, up2(G[1],G2*D2v*D3) if G2*D2v*D3 else G[1]==0,
        up2(G[2],D2v*D2v*G3) if D2v*G3 else G[2]==0]
    print(q,ok, d[2][0], (D2v**2*D3+2*S2v*D2v*D3+D2v**2*S3))
