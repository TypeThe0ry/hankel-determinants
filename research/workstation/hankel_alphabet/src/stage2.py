import glob, collections, sys, itertools
# read survivors
surv=collections.defaultdict(list)   # (p,pi) -> list of (blk tuple, vals tuple per slot)
for f in sorted(glob.glob('out/s1D_p*_pi*_b*.txt')):
    for line in open(f):
        if len(line.split())!=6: continue
        p,pi,b,rgs,vals,cls=line.split()
        p=int(p);pi=int(pi); v=[int(x) for x in vals.split(',')]
        blk=tuple(int(c) for c in rgs); surv[(p,pi)].append((blk,tuple(v[k] for k in blk),cls))
for k in sorted(surv): print('survivors',k,len(surv[k]))
primes=sorted({k[0] for k in surv})
maxJ=int(sys.argv[1]) if len(sys.argv)>1 else 6
hist=collections.Counter(); tasks=set(); pairs=[]; best=99
for p1 in primes:
  for p2 in primes:
    if p1==p2: continue
    A=surv.get((p1,0),[]); B=surv.get((p2,1),[])
    for (ba,va,ca) in A:
      for (bb,vb,cb) in B:
        d={}; joint=tuple(d.setdefault((x,y),len(d)) for x,y in zip(ba,bb)); J=len(d)
        hist[(p1,p2,J)]+=1; best=min(best,J)
        if J<=maxJ:
          rg=''.join(map(str,joint))
          pairs.append((p1,p2,J,rg,va,vb))
          tasks.add((p1,0,rg,','.join(map(str,va))))
          tasks.add((p2,1,rg,','.join(map(str,vb))))
print('min joint blocks over all pairs:',best)
agg=collections.Counter()
for (p1,p2,J),c in hist.items(): agg[J]+=c
print('joint-block histogram (all prime pairs):',sorted(agg.items()))
for (p1,p2,J),c in sorted(hist.items()):
    if J<=7: print(' p1=%d(even shifts) p2=%d(odd shifts) J=%d pairs=%d'%(p1,p2,J,c))
with open('out/s2_pairs.txt','w') as f:
    for x in pairs[:200000]: f.write('%d %d %d %s %s %s\n'%(x[0],x[1],x[2],x[3],','.join(map(str,x[4])),','.join(map(str,x[5]))))
with open('out/s2_tasks.txt','w') as f:
    for t in sorted(tasks): f.write('%d %d %s %s\n'%t)
print('pairs kept',len(pairs),'distinct side tasks',len(tasks))
