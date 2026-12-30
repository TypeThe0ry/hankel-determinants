from fractions import Fraction as Fr
for s0 in (Fr(3,4),Fr(1,2),Fr(0)):
  vs=Fr(1); si=s0; acc=Fr(0); out=[]
  for a in range(0,12):
    neg=2*(1-Fr(3,2)*vs)**2/(vs-si)
    B2=1-3+4*vs+acc-neg      # mu=2, x>=1
    B1=2+vs/2-3+Fr(5,2)*vs+acc-neg
    out.append((a,float(vs),float(vs-si),float(neg),float(B2),float(B1)))
    acc+=Fr(3,2)*vs; si=1-1/(1+si+2*vs); vs=1-1/(1+3*vs)
  print(s0); [print(o) for o in out]
