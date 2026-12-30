# stage 2/3 inside a generic frame: python3 src/gpair.py VARIANT [maxJ]
import glob,re,subprocess,os,sys,collections
os.chdir('/data/projects/math/hankel_alphabet')
V=sys.argv[1]; maxJ=int(sys.argv[2]) if len(sys.argv)>2 else 6
surv=collections.defaultdict(list)
for fn in glob.glob('out/drv/%s_p*_pi*.txt'%V):
    for l in open(fn):
        p,pi,c,vals=l.split(); surv[(int(p),int(pi))].append(list(map(int,vals.split(','))))
print({k:len(v) for k,v in surv.items()})
def canon(x):
    d={}; return [d.setdefault(u,len(d)) for u in x]
hist=collections.Counter(); pairs=[]
for (p1,a),A in surv.items():
  for (p2,b),B in surv.items():
    if a==0 and b==1 and p1!=p2:
      for x in A:
        for y in B:
          jt=canon(list(zip(x,y))); J=max(jt)+1; hist[J]+=1
          if J<=maxJ: pairs.append((J,(p1,0,x),(p2,1,y),jt))
print('joint-block histogram',sorted(hist.items()))
res={}; log=open('logs/gstage3_%s.txt'%V,'a'); cands=0
def run(p,pi,jt,base):
    key=(p,pi,tuple(jt),tuple(base))
    if key in res: return res[key]
    r=subprocess.run(['nice','-n','10','./bin/gstage3','drivers/%s.slots'%V,str(p),str(pi),','.join(map(str,jt)),','.join(map(str,base)),'5'],capture_output=True,text=True,env=dict(os.environ,OMP_NUM_THREADS='16'))
    log.write(r.stdout); log.flush(); res[key]=(int(re.search(r'passL=(\d+)',r.stdout)[1]),r.stdout); return res[key]
pairs.sort(key=lambda t:(t[0],min(t[1][0],t[2][0])))
for J,A,B,jt in pairs:
    first,second=(A,B) if A[0]<=B[0] else (B,A)
    if run(first[0],first[1],jt,first[2])[0]==0: continue
    if run(second[0],second[1],jt,second[2])[0]==0: continue
    cands+=1; print('CANDIDATE',J,A,B,flush=True)
print('pairs<=%d:'%maxJ,len(pairs),'candidates',cands)
