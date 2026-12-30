import sys
sys.path.insert(0,'/data/projects/math/shallit9/shallit9/work/loop1219')
from h import seq, HS
from fractions import Fraction as F
from collections import Counter
a=seq(20000)
allc=Counter(); spc=Counter(); nsp=0; ntot=0
for n in range(40,81,4):
    m=(2*n-1).bit_length()  # block size 2^m >= window length
    B=1<<m
    for k in range(0,6000,3):
        H,S=HS(a,n,k); H,S=int(H),int(S)
        if S==0: continue
        t=F(-H,S); ntot+=1
        # feature: how the window [k,k+2n-2] sits in sigma^m blocks: start offset bucket and whether it crosses a block boundary, plus letters of the two blocks
        off=k%B; cross=(k+2*n-2)//B>k//B
        blk=a[k//B]; nxt=a[k//B+1]
        key=(cross, blk, nxt if cross else 0, (8*off)//B)
        allc[key]+=1
        if abs(t+F(9,4))>F(1,2): spc[key]+=1; nsp+=1
print('windows',ntot,'spikes',nsp)
rows=sorted(allc,key=lambda k:-(spc[k]+0.5)/(allc[k]+1))
for k in rows[:12]: print(k,spc[k],allc[k],'%.3f'%(spc[k]/allc[k]))
print('...')
for k in rows[-5:]: print(k,spc[k],allc[k])
