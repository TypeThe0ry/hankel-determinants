import os,sys,json,glob
RR=[]
for f in glob.glob('survey_*.json'): RR+=json.load(open(f))
os.chdir('../note3/supplement'); exec(open('check_shift1315_b3.py').read().split('UM=27')[0])
for t_ in range(0,60): F['W%d'%t_]=(lambda tt:(lambda i,j:w(i+j+tt+1)))(t_)
from collections import Counter
CC=Counter(); ex=[]
for rr in RR:
    if 'r1' in rr or isinstance(rr['P1'],list): continue
    d,_=DS('W%d'%(rr['m']-1),rr['q']); e,_=DS('W%d'%(rr['m']-1),rr['q']+1)
    k=('TB0' if not rr['TB'] else 'TA0', d*e>0)
    CC[k]+=1
    if d*e<0 and len(ex)<8: ex.append((rr['m'],rr['q'],rr['P1'],rr['P2']))
print(CC, ex)
