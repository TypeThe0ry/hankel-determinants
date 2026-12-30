# Extra checks: Lemma residues chain formulas and Prop posall quantities (N_a<=2, varsigma_b>=2/3), phizero (2,0) depth.
import pickle,sys
from fractions import Fraction as F
R=pickle.load(open('/data/scratch/review_allk2_data.pkl','rb')); c=2
WD={t:R['W'][t][0] for t in R['W']}; WS={t:R['W'][t][1] for t in R['W']}; WG={t:R['W'][t][2] for t in R['W']}
Hh={k:R['H'][k][0] for k in R['H']}; HT={k:R['H'][k][1] for k in R['H']}
sig=lambda t,n: F(WS[t][n],WD[t][n])
from collections import Counter
depth=Counter(); bad=0; pz=Counter()
for m in range(1,63):
    for q in range(1,124):
        d,e,G,Dp=WD[m-1][q],WD[m-1][q+1],WG[m-1][q],WD[m][q]
        Phi=d*HT[m][q+1]+c*e*HT[m][q]
        if Phi==0:
            if d and e and Dp and HT[m][q]:
                k=0; mm,qq=m,q
                while (mm-1)%3==2 and qq%3==0: mm,qq=(mm-1)//3+1,qq//3; k+=1
                pz[k]+=1
            continue
        s0,s1,vs=sig(m-1,q),sig(m-1,q+1),sig(m,q)
        if vs<max(s0,s1): continue
        chain=[(m,q)]; mm,qq=m,q
        while mm%3==0 and qq%3==0: mm//=3; qq//=3; chain.append((mm,qq))
        chain.reverse(); a=len(chain)-1; depth[a]+=1
        for i in (0,1):
            if HT[m][q+i]==0: continue
            prev=None
            for b,(mb,qb) in enumerate(chain):
                p=1-sig(mb,qb); r=1-sig(mb-1,qb+i)
                N=(3*p-1)**2/(2*(r-p))
                if b==0 and (p!=0 or r<F(1,4)): bad+=1
                if b>0 and (p!=1/(4-3*pp) or r!=1/(4-rr-2*pp)): bad+=1
                if N>2 or (b>0 and not N<Nprev) or (1-p)<F(2,3): bad+=1
                pp,rr,Nprev=p,r,N
print('case-2 chains by depth a:',dict(depth),'violations',bad)
print('phizero G-only cases by (2,0)-recursion depth:',dict(pz))
