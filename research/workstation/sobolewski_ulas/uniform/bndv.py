import os,sys,json,glob
RR=[]
for f in glob.glob('survey_*.json'): RR+=json.load(open(f))
os.chdir('../note3/supplement'); exec(open('check_shift1315_b3.py').read().split('UM=27')[0])
for t_ in range(0,60): F['W%d'%t_]=(lambda tt:(lambda i,j:w(i+j+tt+1)))(t_)
for m_ in range(1,60): F['H%d'%m_]=(lambda mm:(lambda i,j:s(i+j+mm)))(m_)
SA=[Q(1)];CA=[Q(-7,2)]
for i in range(6):
    SA.append(3*SA[-1]/(1+3*SA[-1])); CA.append(CA[-1]+Q(3,2)*SA[i]+Q(2,(3**(i+1)-1)*(3**(i+2)-1)))
from collections import Counter
CC=Counter(); ex=[]
for rr in RR:
    if 'r1' in rr or isinstance(rr['P1'],list): continue
    m,q=rr['m'],rr['q']; Wn='W%d'%(m-1)
    d,_=DS(Wn,q); e,_=DS(Wn,q+1)
    tb0 = not rr['TB']
    good = (tb0 and d*e>0) or ((not tb0) and d*e<0)
    if good: CC['square-completion']+=1; continue
    aa=0; mb,qb=m,q
    while mb%9==0 and qb%3==0 and qb>0: mb//=3; qb//=3; aa+=1
    if mb%3 or qb%3==0: CC['unclassified']+=1; ex.append((m,q)); continue
    m1=mb//3; q1=qb//3
    hJ,TJ=DS('H%d'%m1,q1+1); 
    iA = q1+1 if qb%3==2 else q1
    dA,SA_=DS('W%d'%m1,iA); dB,SB=DS('W%d'%(m1-1),q1+1)
    if not(TJ and dA and dB): CC['lowdeg']+=1; ex.append((m,q,'lowdeg')); continue
    ok=True
    for mu,x in ((2,1),(1,2)):
        pred=x+Q(hJ,TJ)+Q(SA_,2*dA)-Q(SB,2*dB)-SA[aa]/2*mu*mu+3*SA[aa]*mu+CA[aa]
        if abs(float(pred)-rr['P%d'%mu])>1e-9: ok=False; ex.append((m,q,mu,float(pred),rr['P%d'%mu]))
    CC[('B1' if qb%3==2 else "B1'"),aa,ok]+=1
print(CC); print(ex[:10])
