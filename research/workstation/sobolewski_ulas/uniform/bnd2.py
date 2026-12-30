import os,sys,json,glob
RR=[]
for f in glob.glob('survey_*.json'): RR+=json.load(open(f))
os.chdir('../note3/supplement'); exec(open('check_shift1315_b3.py').read().split('UM=27')[0])
for t_ in range(0,60): F['W%d'%t_]=(lambda tt:(lambda i,j:w(i+j+tt+1)))(t_)
for m_ in range(1,60): F['H%d'%m_]=(lambda mm:(lambda i,j:s(i+j+mm)))(m_)
from collections import Counter,defaultdict
CC=Counter(); ex=defaultdict(list)
for rr in RR:
    if 'r1' in rr or isinstance(rr['P1'],list): continue
    m,q=rr['m'],rr['q']; Wn='W%d'%(m-1); Hn='H%d'%m
    d,S=DS(Wn,q); e,eS=DS(Wn,q+1)
    hA0,TA0_=DS(Hn,q+1)
    if (TA0_==0) == (d*e<0): continue
    hA,TA=DS(Hn,q+1); hB,TB=DS(Hn,q)
    z='TB0' if TB==0 else 'TA0'
    if z=='TB0': th=Q(hA,TA); sg=Q(eS,e)
    else: th=Q(hB,TB); sg=Q(S,d)
    key=(z,m%3,q%3,m%9,q%9)
    CC[key]+=1
    E2=Q(rr['P2']).limit_denominator(10**9)-(1+th-2*sg) if False else rr['P2']-(1+float(th)-2*float(sg))
    E1=rr['P1']-(2+float(th)-0.5*float(sg))
    if len(ex[key])<3: ex[key].append((m,q,round(E2,4),round(E1,4),str(th),str(sg)))
for k in sorted(CC): print(k,CC[k],ex[k])
