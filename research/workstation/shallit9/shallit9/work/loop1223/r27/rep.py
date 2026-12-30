import sys
sys.path.insert(0,'/data/projects/math/shallit9/shallit9/work/loop1219')
from h import seq
a=seq(1<<17)
L=len(a)
for q in [3,5,6,7,10,12,14,20,24,28,40,48,56,96,192,384, 16,32,64,128,256]:
    best=0;run=0
    for i in range(L-q):
        if a[i]==a[i+q]: run+=1; best=max(best,run)
        else: run=0
    print(q,'max repetition length',best+q,'exponent',round((best+q)/q,3),'defect to 2q-1:',2*q-1-(best+q))
