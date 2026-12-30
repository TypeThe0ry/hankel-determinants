import sys
sys.argv=[sys.argv[0]]+sys.argv[1:]
exec(open('chk.py').read().split("bad=0")[0])
sig=lambda t,n: Fr(S(t,n),D(t,n))
th=lambda k,n: Fr(h(k,n),T(k,n))
viol=0;n1=0;n2=0
for m in range(1,MMAX+1):
  for q in range(0,QMAX+1):
    d,e,Gq,Dp=D(m-1,q),D(m-1,q+1),G(m-1,q),D(m,q)
    Ts=[T(m,q),T(m,q+1)]
    Phi=d*Ts[1]+c*e*Ts[0]
    if Phi==0: continue
    vs=sig(m,q); ss=[sig(m-1,q),sig(m-1,q+1)]
    c1=[i for i in (0,1) if Ts[i]!=0 and ss[i]>vs]
    for mu in range(1,b):
      tau=b-mu; kap=Fr(mu*(2*b-mu),c)
      for ip in (0,1):
        x=tau+Fr(tau*(tau-1),2*c)*vs+Fr(mu*(mu-1),2*c)*ss[ip]
        E=x-b+kap*vs
        if c1:
          n1+=1
          for i in c1:
            v=1-vs
            lhs=c*(E+c*(1-Fr(b,c)*vs)**2/(ss[i]-vs))
            if lhs<0: viol+=1;print("C1",m,q,mu,i,lhs)
        else:
          n2+=1
          assert vs>=max(ss)
          for i in (0,1):
            if Ts[i]==0: continue
            chain=[];mm,qq=m,q
            while True:
              chain.append((mm,qq))
              if mm%b or qq%b: break
              mm//=b;qq//=b
            chain=chain[::-1]; a=len(chain)-1
            ps=[1-sig(M,Q) for M,Q in chain]; rs=[1-sig(M-1,Q+i) for M,Q in chain]
            assert ps[0]==0 and rs[0]>=Fr(1,b+1)
            for al in range(a):
              assert ps[al+1]==1/(b+1-b*ps[al]) and rs[al+1]==1/(b+1-rs[al]-(b-1)*ps[al])
              assert th(chain[al+1][0],chain[al+1][1]+i)==th(chain[al][0],chain[al][1]+i)+Fr(b,2)*(1-ps[al])
            Na=(b*ps[-1]-1)**2/(c*(rs[-1]-ps[-1]))
            assert Na<=Fr(b+1,c)
            th0=th(chain[0][0],chain[0][1]+i)
            r=E+th(m,q+i)-Na
            assert r>th0 or (a==0 and r>=th0), (m,q,mu,i)
print("b",b,"case1",n1,"case2",n2,"viol",viol)
