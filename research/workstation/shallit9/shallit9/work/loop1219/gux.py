import sys
ARGS=sys.argv[1:]
sys.argv=['x']
import gu
from lin import facs, sig
from multiprocessing import Pool
VJ={2:1,3:1,4:1,5:3,6:5,7:9,8:19,9:37}
def U(j):
    w=[2]
    for _ in range(j): w=sig(w)
    return bytes(w)
UU={j:U(j)*2 for j in VJ}
def cert(f,r):
    # smallest certified odd order > r from a square visible in the window, else None
    best=None
    for j,v in VJ.items():
        p=1<<j; uu=UU[j]
        if len(f)<2*p: continue
        for s in range(0,2*v+2):                      # right type: zone starts s letters into the window
            if f[s:s+2*p]==uu and p-v>r: best=min(best or 10**9,p-v)
        for t in range(1,2*v+2):                      # left type: window starts t letters into the zone
            if f[:2*p-t]==uu[t:] and p+v+1>r: best=min(best or 10**9,p+v+1)
    return best
def job(args):
    f,r=args; e=gu.first_bad(f,r); c=cert(f,r)
    g=e-r+1
    return g, (min(g,c) if c else g), f
if __name__=='__main__':
    with Pool(44) as P:
        for r in [int(x) for x in ARGS]:
            F=facs(8*r+16)
            res=P.map(job,[(f,r) for f in F],chunksize=16)
            g0=max(x[0] for x in res); g1,_,f=max((x[1],x[0],x[2]) for x in res)
            print('r',r,'G_u',g0,'ratio %.3f'%(g0/(r+1)),' with square certificates:',g1,'ratio %.3f'%(g1/(r+1)),flush=True)
