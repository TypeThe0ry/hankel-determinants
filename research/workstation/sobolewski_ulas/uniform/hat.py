import os,sys,json; os.chdir('../note3/supplement'); exec(open('check_shift1315_b3.py').read().split('UM=27')[0])
for t in range(0,40): F['W%d'%t]=(lambda tt:(lambda i,j:w(i+j+tt+1)))(t)
for m in range(1,41): F['H%d'%m]=(lambda mm:(lambda i,j:s(i+j+mm)))(m)
def v3(n):
    aa=0
    while n and n%3==0: n//=3;aa+=1
    return aa,n
for m in [int(x) for x in sys.argv[1].split(',')]:
    Wn='W%d'%(m-1); Hn='H%d'%m
    for q in range(1,int(sys.argv[2])):
        a_,mm=v3(m); b_,qq=v3(q)
        if not(a_==b_ and mm%3==2 and qq%3==2): continue
        d,S=DS(Wn,q); e,eS=DS(Wn,q+1); G=bord(Wn,q); hA,TA=DS(Hn,q+1); hB,TB=DS(Hn,q); gm=bord(Hn,q)
        Phi=d*TA+c*e*TB
        if not(d and e and TA and TB and Phi): print(m,q,'degenerate',d!=0,e!=0,TA!=0,TB!=0); continue
        X1=Q(d*TA,Phi); X2=Q(c*e*TB,Phi); Y=Q(G*gm,Phi)
        s_=Q(eS,e)-Q(S,d); t_=Q(hA,TA)-Q(hB,TB); print(json.dumps(dict(m=m,q=q,X1=str(X1),Y=str(Y),U=float(X1*s_),V=float(X1*t_),thq=float(Q(hB,TB)),thq1=float(Q(hA,TA)),sq=float(Q(S,d)),sq1=float(Q(eS,e)))),flush=True)
