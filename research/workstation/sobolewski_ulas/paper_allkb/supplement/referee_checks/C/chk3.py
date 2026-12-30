import sys
exec(open('chk.py').read().split("bad=0")[0])
sig=lambda t,n: Fr(S(t,n),D(t,n))
tau=b-1; mu=1; found=0
for j in range(0,12):
  for q in range(1,9):
    if D(j,q)!=0: continue
    k=b*j+tau; n=b*q+1; m=j+1
    d,e,Gq=D(j,q),D(j,q+1),G(j,q)
    if D(m,q)==0: continue
    vs=sig(m,q); x=tau+Fr(tau*(tau-1),2*c)*vs
    P=d*h(m,q+1)+c*e*h(m,q)+c**q*Gq*((x-b)*D(m,q)+Fr(mu*(2*b-mu),c)*S(m,q))
    Phi=c**q*Gq*D(m,q); F=D(m,q)**(tau-1)
    H=h(k,n); TT=T(k,n)
    found+=1
    print(j,q,"h",H,"F*P",F*P,"T",TT,"F*Phi",F*Phi, "ratio", (Fr(H,F*P) if P else None), (Fr(TT,F*Phi) if Phi else None))
print("found",found)
