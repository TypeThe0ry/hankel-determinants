exec(open('recgen.py').read().split("def dcl")[0].replace("print(","(lambda *a,**k:None)("))
from fractions import Fraction as F
def rep(n):
    s=''
    while n: s=str(n%b)+s; n//=b
    return s or '0'
for v in [F(1),F(1,5),F(1,2),F(-1),F(1,25),F(1,3),F(0)]:
    print(v,[rep(q) for q in DS if DS[q]==(v,F(1))][:30])
G=[q for q in range(0,max(DS)-1) if DS[q+1][0]*DS[q][1]-DS[q][0]*DS[q+1][1]==0 and DS[q]!=(0,0) and DS[q+1]!=(0,0)]
print('seed g=0 with both pairs nonzero:',[rep(q) for q in G][:40])
