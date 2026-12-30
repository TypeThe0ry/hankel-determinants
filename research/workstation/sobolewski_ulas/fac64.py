import sys
from roots import *
from collections import defaultdict
NMAX=int(sys.argv[1]); seen=defaultdict(list)
for n in range(2,NMAX+1):
    P,rs=numer(n)
    for f,e in P.factor()[1]:
        if f.degree()<=4: seen[(f.degree(),str(f))].append(n)
for (d,f),ns in sorted(seen.items()):
    print(d,f,'count',len(ns),'first',ns[:4],'last',ns[-1])
