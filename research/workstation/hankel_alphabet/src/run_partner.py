# For every partition of a good mod-9 map (from logs/p3lift_pi{q}.txt), search the other shift parity
# at primes PR for a mod-p base constant on the partition + good lifts mod p^2 (bin/partner).
import subprocess, os, re, time, sys
from concurrent.futures import ThreadPoolExecutor
os.chdir('/data/projects/math/hankel_alphabet')
open('logs/partner_runner.pid','w').write(str(os.getpid()))
PR=[5,7,11,13,17]
NPROC=int(sys.argv[1]) if len(sys.argv)>1 else 12
done=set()
if os.path.exists('logs/partner.txt'):
    for l in open('logs/partner.txt'):
        m=re.match(r'SUMMARY p=(\d+) parity=(\d+) rgs=(\d+)',l)
        if m: done.add((int(m[1]),int(m[2]),m[3]))
def parts():
    out={}
    for q in (0,1):
        f='logs/p3lift_pi%d.txt'%q
        if not os.path.exists(f): continue
        for l in open(f):
            if not l.startswith('P3LIFT'): continue
            v=l.split('slots=')[1].strip().split(','); d={}
            rg=''.join(str(d.setdefault(x,len(d))) for x in v)
            out[(1-q,rg)]=len(d)
    return out
def run(t):
    B,p,par,rg=t
    r=subprocess.run(['nice','-n','10','./bin/partner',str(p),str(par),rg],capture_output=True,text=True,env=dict(os.environ,OMP_NUM_THREADS='2'))
    with open('logs/partner.txt','a') as f: f.write(r.stdout)
    if 'PARTNER' in r.stdout:
        with open('logs/partner_hits.txt','a') as f: f.write(''.join(l+'\n' for l in r.stdout.splitlines() if l.startswith(('PARTNER','BASE'))))
    return t
while True:
    P=parts()
    tasks=sorted((B,p,par,rg) for (par,rg),B in P.items() for p in PR if (p,par,rg) not in done)
    finished=all(os.path.exists('logs/p3lift_pi%d.txt'%q) and 'SUMMARY' in open('logs/p3lift_pi%d.txt'%q).read() for q in (0,1))
    if not tasks:
        if finished: break
        time.sleep(120); continue
    tasks=tasks[:NPROC*20]
    with ThreadPoolExecutor(NPROC) as ex:
        for t in ex.map(run,tasks): done.add((t[1],t[2],t[3]))
print('partner runner finished',flush=True)
