import sys
ARGS=sys.argv[1:]; sys.argv=['x']
import gu
from lin import facs, sig
from multiprocessing import Pool
VJ={6:5,7:9,8:19}
def U(j):
    w=[2]
    for _ in range(j): w=sig(w)
    return bytes(w)
UU={j:U(j)*2 for j in VJ}
TMAX=6
def sqtype(ext):
    # ext = one predecessor letter + window. returns (p, v, t0) if window start = zone start + t0, |t0|<=TMAX
    f=ext[1:]
    for j,v in VJ.items():
        p=1<<j; uu=UU[j]
        for t in range(0,TMAX+1):
            if len(f)>=2*p-t+1 and f[:2*p-t]==uu[t:] and (t==0 or ext[0]==uu[t-1]): return (p,v,t)
        for s in range(1,TMAX+1):
            if len(f)>=s+2*p+1 and f[s:s+2*p]==uu: return (p,v,-s)
    return None
def job(args):
    ext,r=args; f=ext[1:]
    e=gu.first_bad(f,r)
    if e is not None: assert gu.exact_bad(f,r,e)
    return (e-r+1 if e is not None else None), sqtype(ext)
if __name__=='__main__':
    r1,r2=int(ARGS[0]),int(ARGS[1])
    with Pool(44) as P:
        for r in range(r1,r2+1):
            F=facs(8*r+17)
            res=P.map(job,[(x,r) for x in F],chunksize=16)
            assert all(g is not None for g,_ in res)
            gall=max(g for g,_ in res)
            gns=max(g for g,t in res if t is None)
            sq=[(p+v+1) for g,t in res if t is not None for p,v,_ in [t]]
            sqb=max(sq) if sq else 0
            kap=max((gns+1)/(r-1), sqb/(r-1))
            print('r',r,'G_all',gall,'G_nonsquare',gns,'(Gns+1)/(r-1) %.4f'%((gns+1)/(r-1)),'square windows',len(sq),'max(p+v+1)',sqb,'-> %.4f'%(sqb/(r-1)),'kappa_r %.4f'%kap,flush=True)
