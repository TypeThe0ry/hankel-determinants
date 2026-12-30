exec(open('red11.py').read().split('bad=0')[0])
from collections import defaultdict
lab=defaultdict(set)
mins=defaultdict(lambda:9e9)
for n in range(1,240):
    if not any(inD(e) for e in range(n-2,n+12)): continue
    q,rho=divmod(n,3)
    if rho!=1: continue
    u,rr=divmod(q,3)
    lab[rr].add(tuple(o for o in range(-4,5) if inD(u+o)))
    d4,S4=DS('W4',q); x=2+Q(S4,2*d4)
    P,Ph=P4mu(q,x,1)
    hu,Tu=DS('H2',u); hv,Tv=DS('H2',u+1)
    if Ph:
        V=Q(P,Ph); base=Q(hv,Tv) if rr==2 and Tv else (Q(hu,Tu) if rr==0 and Tu else 0)
        mins[(rr,u%3)]=min(mins[(rr,u%3)],float(V-x-base))
        if V<=0: print('NONPOS',n)
    else: print('Phi0',n,q,rr,'P',P!=0)
print(dict(lab)); print(dict(mins))
