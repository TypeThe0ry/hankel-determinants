import os,sys,json,glob
RR=[]
for f in glob.glob('survey_*.json'): RR+=json.load(open(f))
os.chdir('../note3/supplement'); exec(open('check_shift1315_b3.py').read().split('UM=27')[0])
for t_ in range(0,60): F['W%d'%t_]=(lambda tt:(lambda i,j:w(i+j+tt+1)))(t_)
for m_ in range(1,60): F['H%d'%m_]=(lambda mm:(lambda i,j:s(i+j+mm)))(m_)
from collections import Counter
CC=Counter(); ex=[]
for rr in RR:
    m,q=rr['m'],rr['q']
    if m%3 or q%3!=2 or isinstance(rr['P1'],list): continue
    m1=m//3; q1=q//3
    hJ,TJ=DS('H%d'%m1,q1+1); dA,SA=DS('W%d'%m1,q1+1); dB,SB=DS('W%d'%(m1-1),q1+1)
    if not(TJ and dA and dB): CC['lowdeg']+=1; continue
    for mu,x in ((2,1),(1,2)):
        pred=Q(hJ,TJ)+Q(SA,2*dA)-Q(SB,2*dB)+x+3*mu-Q(7,2)-Q(mu*mu,2)
        ok=abs(float(pred)-rr['P%d'%mu])<1e-9
        CC[('TB0' if not rr['TB'] else 'TB!=0'),ok]+=1
        if not ok and len(ex)<6: ex.append((m,q,mu,float(pred),rr['P%d'%mu]))
print(CC,ex)
