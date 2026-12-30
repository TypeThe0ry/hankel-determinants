exec(open('k13a.py').read().split('bad=0')[0])
F['W5']=lambda i,j:w(i+j+6); F['H14']=lambda i,j:s(i+j+14); F['H15']=lambda i,j:s(i+j+15)
def sgn(a,b):
    if b==0: return 'z' if a==0 else 'X'
    v=Q(a,b); return str(v)
for q in range(0,30):
    D1,S1=DS('W1',q); D1v,S1v=DS('W1',q+1); G1=bord('W1',q)
    D2,S2=DS('W2',q); D2v,S2v=DS('W2',q+1); G2=bord('W2',q)
    D5=[DS('W5',3*q+r) for r in range(3)]; G5=[bord('W5',3*q+r) for r in range(3)]
    p=[D1*D2*D2+S1*D2*D2+2*S2*D1*D2, D1v*D2*D2+S1v*D2*D2+2*S2*D1v*D2, D1v*G2*G2]
    g=[G1*D2*D2, D1v*G2*D2, D1v*D2v*G2]
    print(q,inD(q),[sgn(D5[r][0],p[r]) for r in range(3)],[sgn(G5[r],g[r]) for r in range(3)], [ (D5[r][0]!=0) for r in range(3)],[G5[r]!=0 for r in range(3)])
