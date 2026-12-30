exec(open('recgen.py').read().split("def dcl")[0].replace("print(","(lambda *a,**k:None)("))
import re
def rep(n):
    s=''
    while n: s=str(n%b)+s; n//=b
    return s or '0'
Q=N//b
Zq=set(q for q in range(1,Q) if DS[q]==(0,0))
G=set(q for q in range(0,Q) if DS[q+1][0]*DS[q][1]-DS[q][0]*DS[q+1][1]==0)
if (b,a) in [(4,3),(5,3)]:
    pz=lambda s: re.fullmatch(r'1\d*',s) and not re.fullmatch(r'10*',s); pg=lambda s: re.fullmatch(r'1\d*',s)
else:
    pz=lambda s: s=='2' or re.fullmatch(r'2\d*',s) or (re.fullmatch(r'1\d*',s) and not re.fullmatch(r'10*',s)) or re.fullmatch(r'[34]\d*2\d*[1-4]\d*',s)
    pg=lambda s: re.fullmatch(r'[12]\d*',s) or (s[0] in '34' and (s[-1]=='2' or pz(s) or pz(rep(int(s,5)+1))))
bz=[q for q in range(1,Q-1) if (q in Zq)!=bool(pz(rep(q)))]; bg=[q for q in range(0,Q-1) if (q in G)!=bool(pg(rep(q)))]
x=[DS[q][0] for q in range(1,Q) if q not in Zq]
print(b,a,'Q',Q,'bad Zq',bz[:5],'bad G',bg[:5],'x range',float(min(x)),float(max(x)), 'tau0 among nonzero q>=1:',[q for q in range(1,Q) if q not in Zq and DS[q][1]==0][:3])
