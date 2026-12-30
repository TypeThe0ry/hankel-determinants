import sys; sys.path.insert(0,'.')
from h import *
from multiprocessing import Pool
import pickle
a=seq(1<<11)
def f(n): return n,[int(y) for y in HS(a,n,0)]
if __name__=='__main__':
    R=dict(Pool(46).imap_unordered(f,range(1,401),chunksize=1))
    pickle.dump(R,open('col0.pkl','wb'))
    from fractions import Fraction as F
    def v2(x): return (x&-x).bit_length()-1 if x else 99
    ints=[(n,-R[n][0]//R[n][1]) for n in R if R[n][1] and R[n][0]%R[n][1]==0]
    print('S=0 at n:',sorted(n for n in R if R[n][1]==0))
    print('integer roots (n,t):',sorted(ints))
    print('v2(H_n(0)) n=1..130:',[v2(R[n][0]) for n in range(1,131)])
    print('v2(S_n(0)) n=1..130:',[v2(R[n][1]) for n in range(1,131)])
    print('t_W n=1..40:',[str(F(-R[n][0],R[n][1])) if R[n][1] else None for n in range(1,25)])
    print('t_W float n=25..400 min,max:',min(-R[n][0]/R[n][1] for n in range(25,401)),max(-R[n][0]/R[n][1] for n in range(25,401)))
    import math
    print('closest root to 0 and to integers n>=16:',min((abs(-R[n][0]/R[n][1]),n) for n in range(16,401)), min((abs(-R[n][0]/R[n][1]-round(-R[n][0]/R[n][1])),n) for n in range(16,401)))
