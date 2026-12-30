# re-screen stage-1 survivors at i<3000, n<=63 (mod p, class zero-free); writes out/s1D_*.txt
import subprocess, glob, sys, re
from concurrent.futures import ThreadPoolExecutor
def chk(l):
    p,pi,b,rg,vals,cls=l.split(); v=vals.split(',')
    args=[v[int(c)] for c in rg]
    out=subprocess.run(['./bin/sanity',p,p,pi,'3000','63']+args,capture_output=True,text=True).stdout.strip().splitlines()[-1]
    m=re.search(r'zeros even-n (\d+).*odd-n (\d+).*stuck (\d+)',out); ze,zo,st=map(int,m.groups())
    c=('E' if ze==0 and st==0 else '')+('O' if zo==0 and st==0 else '')
    return l,c
for f in sys.argv[1:]:
    lines=[l for l in open(f) if len(l.split())==6]
    with ThreadPoolExecutor(16) as ex: res=list(ex.map(chk,lines))
    g=f.replace('/s1_','/s1D_')
    with open(g,'w') as fo:
        for l,c in res:
            if c: fo.write(' '.join(l.split()[:5]+[c])+'\n')
    print(f,len(lines),'->',sum(1 for _,c in res if c),flush=True)
