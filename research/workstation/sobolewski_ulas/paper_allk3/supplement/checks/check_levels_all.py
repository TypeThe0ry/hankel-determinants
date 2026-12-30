# Exact check of Proposition levels (b),(c), all residues: |T| = |formula|, and h*Tf == T*hf
# (same sign and same power of c in h and T).  j=0..5, q<12.
exec(open('check_closed_form.py').read().split('TM,NM=')[0])
def P(m,q,mu,x):
    Wm=lambda i,j:w(i+j+m); H=lambda i,j:s3(i+j+m)
    d,e=det(q,Wm),det(q+1,Wm); S0,S1=adj1(q,Wm),adj1(q+1,Wm); G=bord(q,Wm)
    h0,h1=det(q,H),det(q+1,H); T0,T1=adj1(q,H),adj1(q+1,H); ga=bord(q,H)
    Pv=d*h1+c*e*h0+((x+2*mu-3)*d-Fr(mu*mu,c)*S0)*T1+c*((x+2*mu-3)*e-Fr(mu*mu,c)*S1)*T0-2*mu*G*ga
    return Pv, d*T1+c*e*T0
C=Counter()
for j in range(0,6):
  W=lambda i,k:w(i+k+j+1); W1=lambda i,k:w(i+k+j+2); Hm=lambda i,k:s3(i+k+j+1)
  for q in range(0,12):
    Dq,Dq1=det(q,W),det(q+1,W); sq=Fr(adj1(q,W),Dq) if Dq else None; sq1=Fr(adj1(q+1,W),Dq1) if Dq1 else None
    Dp=det(q,W1); sp=Fr(adj1(q,W1),Dp) if Dp else None
    hm=lambda n:det(n,Hm); Tm=lambda n:adj1(n,Hm)
    cases=[]
    if Dq: cases.append((3*j+1,3*q, c**(2*q)*Dq*Dq*(hm(q)+(2-Fr(3,2)*sq)*Tm(q)), c**(2*q)*Dq*Dq*Tm(q)))
    if Dq:
        Pv,Ph=P(j+1,q,2,1+sq/2); cases.append((3*j+1,3*q+1,c**(2*q)*Dq*Pv,c**(2*q)*Dq*Ph))
    if Dq1:
        Pv,Ph=P(j+1,q,2,1+sq1/2); cases.append((3*j+1,3*q+2,c**(2*q+1)*Dq1*Pv,c**(2*q+1)*Dq1*Ph))
    if Dp and Dq: cases.append((3*j+2,3*q,c**(2*q)*Dp*Dq*(hm(q)+(1+(sp-sq)/2)*Tm(q)),c**(2*q)*Dp*Dq*Tm(q)))
    if Dp:
        Pv,Ph=P(j+1,q,1,2+sp/2); cases.append((3*j+2,3*q+1,c**(2*q)*Dp*Pv,c**(2*q)*Dp*Ph))
    if Dp and Dq1: cases.append((3*j+2,3*q+2,c**(2*q+1)*Dp*Dq1*(hm(q+1)+(1+(sp-sq1)/2)*Tm(q+1)),c**(2*q+1)*Dp*Dq1*Tm(q+1)))
    for k,n,hf,Tf in cases:
      if n==0: continue
      Hk=lambda i,l:s3(i+l+k); h,T=det(n,Hk),adj1(n,Hk)
      ok = abs(T)==abs(Tf) and h*Tf==T*hf and abs(h)==abs(hf)
      C[(k%3,n%3,ok)]+=1
print(C)
