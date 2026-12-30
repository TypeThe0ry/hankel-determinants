exec(open('k7f.py').read().split('Q=lambda')[0])
def fr(f,n):
    a,b=DS(f,n); return fmpq(a,b) if b else None
def sgm(f,n):
    a,b=DS(f,n); return fmpq(b,a) if a else None
for q in range(1,90):
    if q%3==0 or not (need1(q) or need2(q)): continue
    u=q//3
    d,S=DS(W2,q); e,eS=DS(W2,q+1); G=bord(W2,q); hA,TA=DS(H3,q+1); hB,TB=DS(H3,q); gm=gam(H3,q)
    x=fmpq(1)
    P,Phi=P2(q,x)
    if q%3==1:
        base=x+1+fmpq(hB,TB)-2*fmpq(S,d)
    else:
        base=x+1+fmpq(hA,TA)-2*fmpq(eS,e)
    diff=P/Phi-base
    print(q,u,cls(u),'diff',diff,'| th_u',fr(H1,u),'th_u1',fr(H1,u+1),'sig_u',sgm(W,u),'sig_u1',sgm(W,u+1),'s1_u',sgm(W1,u),'s1_u1',sgm(W1,u+1))
