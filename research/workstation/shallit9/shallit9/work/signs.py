import sys
sys.path.insert(0,'work');sys.path.insert(0,'tools')
from seq import term
exec(open('work/v2.py').read().split("for n in list")[0])
from collections import Counter
for n in range(1,31):
    L=2*n-1; ws={}
    for k in range(len(u)-L):
        w=tuple(u[k:k+L]); ws.setdefault(w,k)
    c=Counter()
    for w in ws:
        h=bareiss([list(w[i:i+n]) for i in range(n)]); c['+' if h>0 else '-']+=1
    print(n,len(ws),dict(c))
