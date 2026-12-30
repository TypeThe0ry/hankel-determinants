import subprocess, os, sys, re
os.chdir('/data/projects/math/hankel_alphabet')
open('logs/stage3_runner.pid','w').write(str(os.getpid()))
thr=sys.argv[1] if len(sys.argv)>1 else '16'
maxJ=int(sys.argv[2]) if len(sys.argv)>2 else 6
res={}
if os.path.exists('logs/stage3.txt'):
    for l in open('logs/stage3.txt'):
        m=re.match(r'SUMMARY p=(\d+) parity=(\d+) rgs=(\d+) base=(\S+) lifts=\d+ passS=\d+ passL=(\d+)',l)
        if m: res[(int(m[1]),int(m[2]),m[3],m[4])]=int(m[5])
env=dict(os.environ,OMP_NUM_THREADS=thr)
def run(key):
    if key in res: return res[key]
    p,pi,rg,base=key
    r=subprocess.run(['nice','-n','10','./bin/stage3',str(p),str(pi),rg,base,'20'],capture_output=True,text=True,env=env)
    with open('logs/stage3.txt','a') as f: f.write(r.stdout)
    m=re.search(r'passL=(\d+)',r.stdout); res[key]=int(m[1]); return res[key]
pairs=[]
for l in open('out/s2_pairs.txt'):
    p1,p2,J,rg,va,vb=l.split(); p1=int(p1);p2=int(p2);J=int(J)
    if J>maxJ: continue
    A=(p1,0,rg,va); B=(p2,1,rg,vb)
    ca,cb=p1**(J-1),p2**(J-1)
    first,second=(A,B) if ca<=cb else (B,A)
    pairs.append((J,min(ca,cb),max(ca,cb),first,second))
pairs.sort()
print(len(pairs),'pairs',flush=True)
cand=0; skipped=0
for J,c1,c2,first,second in pairs:
    if run(first)==0: skipped+=1; continue
    if run(second)==0: continue
    cand+=1
    with open('logs/stage3_candidates.txt','a') as f: f.write('CANDIDATE J=%d first=%s second=%s\n'%(J,first,second))
    print('CANDIDATE',J,first,second,flush=True)
print('done: candidates',cand,'pairs killed by first side',skipped,flush=True)
