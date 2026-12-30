# Strict gap constant with square certificates.  For r in [r1,r2]: every extended factor (one predecessor letter + window of
# length Lb) gets  ratio = (e-r+2)/(r-1)  [linear witness]  or, if an occurrence is k=q*p+t with a_q a_{q+1}=22 and
# max(t,1-t)<=p/7, r<=15p/14-max(t,0), Lb>=15p/7+2 : cert=(15p/14+0.93)/(r-1).   kappa_r = max over factors of min(ratio, cert).
import sys
ARGS=sys.argv[1:]; sys.argv=['x']
import gu
from multiprocessing import Pool
sys.path.insert(0,'/tmp/claude-0/s/671959777721/scratchpad')
from h import seq
a=seq(1<<16); A=bytes(a)
VJ={5:3,6:5,7:9,8:19}
def cert(occ,r,Lb):
    best=None
    for k in occ:
        for j,v in VJ.items():
            p=1<<j
            for q in (k//p-1,k//p,k//p+1):
                if q<1 or A[q]!=2 or A[q+1]!=2: continue
                t=k-q*p
                if max(t,1-t)<=p/7 and r<=15*p/14-max(t,0) and Lb>=15*p/7+2:
                    c=(15*p/14+0.93)/(r-1)
                    if best is None or c<best[0]: best=(c,p,t,k)
    return best
def job(args):
    f,r=args
    e=gu.first_bad(f,r)
    if e is None: return None
    assert gu.exact_bad(f,r,e)
    return e
if __name__=='__main__':
    r1,r2=int(ARGS[0]),int(ARGS[1])
    with Pool(44) as P:
        for r in range(r1,r2+1):
            Lb=8*r+16
            occ={}
            for k in range(1,len(A)-Lb-1):
                occ.setdefault(A[k-1:k+Lb],[]).append(k)
            assert len(occ)==7*(Lb+1)-7, (len(occ),7*(Lb+1)-7)
            keys=sorted(occ)
            es=P.map(job,[(x[1:],r) for x in keys]+[(A[0:Lb],r)],chunksize=16)
            assert all(e is not None for e in es)
            kap=0; nb=0; worst=None; kap_lin=0
            for x,e in zip(keys+[None],es):
                rat=(e-r+2)/(r-1); kap_lin=max(kap_lin,rat)
                val=rat
                if x is not None:
                    c=cert(occ[x][:40],r,Lb)
                    if c is not None and c[0]<rat: val=c[0]; nb+=1
                if val>kap: kap=val; worst=(occ[x][0] if x is not None else 0, e, rat)
            print('r',r,'kappa_linear %.4f'%kap_lin,'kappa_with_squares %.4f'%kap,'certified factors',nb,'worst (k,e,linear ratio)',worst,flush=True)
