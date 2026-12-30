import sys
sys.path.insert(0,'/data/projects/math/shallit9/shallit9/work/loop1219')
from h import seq, hank
from collections import Counter, defaultdict
a=seq(6000)
# sign of H_n(k) and its dependence on (n mod 4, k mod 2^j)
tab=defaultdict(Counter)
for n in range(1,41):
    for k in range(0,1024):
        d=hank(a,n,k).det()
        s=1 if d>0 else -1
        for j in (0,1,2,3,4):
            tab[(n%4,j,k%(1<<j))][s]+=1
for j in (0,1,2,3,4):
    det=0;tot=0
    for key,c in tab.items():
        if key[1]!=j: continue
        tot+=1
        if len(c)==1: det+=1
    print('k mod 2^%d with n mod 4: classes %d, sign-constant classes %d'%(j,tot,det))
# sign vs n alone for k=0 column
print('k=0 signs n=1..40:',''.join('+' if hank(a,n,0).det()>0 else '-' for n in range(1,41)))
# fraction positive per n mod 4
for r in range(4):
    c=tab[(r,0,0)]; print('n mod 4 =',r,dict(c))
