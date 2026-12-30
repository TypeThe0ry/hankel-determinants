import os,sys,json,glob
from fractions import Fraction as Fr
R=[]
for f in glob.glob('survey_*.json'): R+=json.load(open(f))
os.chdir('../note3/supplement'); exec(open('check_shift1315_b3.py').read().split('UM=27')[0])
for t_ in range(0,60): F['W%d'%t_]=(lambda tt:(lambda i,j:w(i+j+tt+1)))(t_)
for m_ in range(1,60): F['H%d'%m_]=(lambda mm:(lambda i,j:s(i+j+mm)))(m_)
def v3(n):
    aa=0
    while n and n%3==0: n//=3;aa+=1
    return aa,n
SIGS=[Fr(1)];CCA=[Fr(-5,2)]
for i in range(6):
    SIGS.append(3*SIGS[-1]/(1+3*SIGS[-1])); CCA.append(CCA[-1]+Fr(3,2)*SIGS[i]+Fr(2,(3**(i+1)-1)*(3**(i+2)-1)))
from collections import Counter
cnt=Counter(); probs=[]
for r in R:
    m,q=r['m'],r['q']
    a_,m0=v3(m); b_,q0=v3(q) if q else (99,0)
    hat = q>0 and a_==b_ and m0%3==2 and q0%3==2
    if 'r1' not in r:
        cnt['boundary', hat, all(isinstance(r.get('P%d'%mu),float) and r['P%d'%mu]>0 for mu in (1,2))]+=1; continue
    if hat:
        j=(m0-2)//3; u=(q0-2)//3
        hJ,TJ=DS('H%d'%(j+1),u+1); dJ,SJ=DS('W%d'%j,u+1)
        ok=True
        for mu,x in ((2,1),(1,2)):
            pred=x+Fr(hJ,TJ)-Fr(3,2)*Fr(SJ,dJ)-SIGS[a_]/2*mu*mu+3*SIGS[a_]*mu+CCA[a_]
            if abs(float(pred)-r['P%d'%mu])>1e-9: ok=False; probs.append((m,q,mu,float(pred),r['P%d'%mu]))
        cnt['hat-closed-form', ok]+=1; continue
    rp=r['r1']-1; A=r['bp']; Y=r['Wp']/(2*r['r1'])
    if rp>=0: cnt['convex', r['P1']>0 and r['P2']>0]+=1
    else:
        bb=1/r['r1']; cs = bb*A>=-1e-12 and bb*r['Dp']<=1e-12 and Y<=1e-12
        cnt['nonconvex-CS', cs]+=1
        if not cs: probs.append(('noCS',m,q))
for k,v in sorted(cnt.items(),key=str): print(k,v)
print('total',sum(cnt.values())); print(probs[:20])
