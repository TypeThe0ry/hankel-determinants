import sys; sys.path.insert(0,'.')
from h import *
from fractions import Fraction as F
from multiprocessing import Pool
import collections
a=seq(1<<15)
def v2(x): return (x&-x).bit_length()-1 if x else 99
def row(n):
    L=2*n-1; seen={}
    for k in range(len(a)-L):
        f=tuple(a[k:k+L])
        if f not in seen: seen[f]=k
    out=[]
    for f,k in seen.items():
        H,S=[int(y) for y in HS(a,n,k)]
        x=float(F(-H,S)+F(9,4))
        out.append((n,k,x,v2(H),v2(S)))
    return out
if __name__=='__main__':
    R=[c for r in Pool(44).imap(row,range(60,131)) for c in r]
    sp=[c for c in R if abs(c[2])>0.5]
    print('cells',len(R),'spikes |x|>0.5:',len(sp))
    def st(C): 
        m=len(C); return 'H odd %.3f  S odd %.3f  mean v2H %.2f  mean v2S %.2f  v2S>v2H %.3f'%(sum(c[3]==0 for c in C)/m,sum(c[4]==0 for c in C)/m,sum(c[3] for c in C)/m,sum(c[4] for c in C)/m,sum(c[4]>c[3] for c in C)/m)
    print('all   :',st(R)); print('spikes:',st(sp))
    print('k mod 4 of spikes:',sorted(collections.Counter(c[1]%4 for c in sp).items()),' (n+k) mod 4:',sorted(collections.Counter((c[0]+c[1])%4 for c in sp).items()))
    print('a_k a_{k+2n-2} letters at window ends:',sorted(collections.Counter((a[c[1]],a[c[1]+2*c[0]-2]) for c in sp).items()))
    print('base rate ends:',sorted((k,round(v/len(R)*len(sp),1)) for k,v in collections.Counter((a[c[1]],a[c[1]+2*c[0]-2]) for c in R).items()))
    for c in sorted(sp)[:60]: print((c[0],c[1]),'x=%.2f'%c[2],'v2H',c[3],'v2S',c[4])
