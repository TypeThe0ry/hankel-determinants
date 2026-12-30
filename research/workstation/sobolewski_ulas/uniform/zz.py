import os,sys,json,glob
RR=[]
for f in glob.glob('survey_*.json'): RR+=json.load(open(f))
os.chdir('../note3/supplement'); exec(open('check_shift1315_b3.py').read().split('UM=27')[0])
for t_ in range(0,60): F['W%d'%t_]=(lambda tt:(lambda i,j:w(i+j+tt+1)))(t_)
for m_ in range(1,60): F['H%d'%m_]=(lambda mm:(lambda i,j:s(i+j+mm)))(m_)
from collections import Counter
CC=Counter(); ex=[]
for rr in RR:
    if not isinstance(rr['P1'],list) and not isinstance(rr['P2'],list): continue
    if not(rr['d'] and rr['e'] and rr['TA'] and rr['TB']) or rr['G']: continue
    m,q=rr['m'],rr['q']
    gm=bord('H%d'%m,q)
    CC[(m%3,q%3,m%9,q%9), gm!=0]+=1
    if len(ex)<10: ex.append((m,q,gm!=0))
print(CC); print(ex)
