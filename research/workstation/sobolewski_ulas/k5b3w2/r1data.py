exec(open('red5.py').read().split('N=130')[0])
for q in range(0,30):
    d2,s2=DS(W2,q); d1,s1=DS(W1,q); e1,es1=DS(W1,q+1); g1=bord(W1,q)
    hA,TA=DS(H2,q+1); hB,TB=DS(H2,q); gm=gam(H2,q)
    if d1==0 or d2==0 or hA==0:
        print(q,'skip d1',d1!=0,'d2',d2!=0,'hA',hA!=0); continue
    lam=1+(fmpq(s2,d2)-fmpq(s1,d1))/2; a=-fmpq(g1,d1); dl=fmpq(e1,d1)
    X1=(hA+lam*TA)/hA; X2=c*dl*(hB+lam*TB)/hA; X3=(-a*a*TB+2*a*gm)/hA
    print(q, 'inD',[x for x in (-1,0,1) if inD(q+x)], 'lam',float(lam),'dl',float(dl),'X1 %.3f X2 %.3f X3 %.3f'%(X1,X2,X3), 'sum %.3f'%(X1+X2+X3), 'th2A', (float(fmpq(hA,TA)) if TA else None), 'th2B',(float(fmpq(hB,TB)) if TB and hB else None),'aG/hA', float(a*gm/hA))
