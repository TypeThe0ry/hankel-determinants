exec(open('red5.py').read().split('N=130')[0])
W0=lambda i,j:1+nu(i+j+1)
def Pphi(q):
    d1,s1=DS(W1,q); e1,es1=DS(W1,q+1); g1=bord(W1,q)
    hA,TA=DS(H2,q+1); hB,TB=DS(H2,q); gm=gam(H2,q); d2,s2=DS(W2,q)
    t=2+fmpq(s2,d2)/2
    P=d1*hA+2*e1*hB+((t-1)*d1-fmpq(s1,2))*TA+2*((t-1)*e1-fmpq(es1,2))*TB-2*g1*gm
    Phi=d1*TA+2*e1*TB
    return P/Phi, t
sg=lambda f,n: (lambda d,s: fmpq(s,d))(*DS(f,n))
for u in (0,2,6,8,18,20,24,26):
    for q,kind in ((3*u+2,'3u+2'),(3*u,'3u'),(3*u+3,'3u+3 (q in D-1?)')):
        if q==0: continue
        if not (inD(q) or inD(q+1)): continue
        v,t=Pphi(q)
        h1,T1=DS(H1,u+1); th=fmpq(h1,T1)
        print(u,kind,q,'P/Phi',float(v),'th1_{u+1}',float(th),'diff',float(v-th),'sig_u',sg(W0,u) if u else 0,'sig_u1',sg(W0,u+1),'s1_u',sg(W1,u),'s1_u1',sg(W1,u+1),'t',t)
