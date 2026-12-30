import sys; sys.path.insert(0,'.')
from h import *
import pickle, random
from flint import nmod_mat
a=seq(1<<15); x=[c&1 for c in a]
(wins,)=pickle.load(open('win.pkl','rb'))
def v2(z):
    z=abs(int(z)); return (z&-z).bit_length()-1 if z else 99
def recur(k,l):
    # solve order-l recurrence mod 2: sum_{s<=l} q_s x[k+i+s]=0, q_l=1, using first l equations (H_l(k) odd)
    A=nmod_mat(l,l,[x[k+i+s] for i in range(l) for s in range(l)],2)
    b=nmod_mat(l,1,[x[k+i+l] for i in range(l)],2)
    q=A.solve(b)
    return [int(q[s,0]) for s in range(l)]+[1]
random.seed(3); ok=bad=0; tested=0
cand=[w for w in wins if w[2]>=4 and w[0]<=45 and w[3]]
for n0,m0,g,_ in random.sample(cand,300):
    l=n0-1
    for n in range(n0,n0+g):
        for m in range(m0,m0+g):
            dt,dl,dr=n-l,m-m0+1,m0+g-m
            if dt>min(dl,dr): continue      # region where the kernel is spanned by shifts of Q
            k=m-n+1; d=dt
            q=recur(k,l)
            # check recurrence holds on the rows needed
            B=[[ (sum(q[s]*q[t]*a[k+i+j+s+t] for s in range(l+1) for t in range(l+1))) for j in range(d)] for i in range(d)]
            if any(B[i][j]%2 for i in range(d) for j in range(d)): bad+=1; continue
            det=nmod_mat(d,d,[(B[i][j]//2)%2 for i in range(d) for j in range(d)],2).det()
            tested+=1
            vh=v2(hank(a,n,k).det())
            if (vh==d)==(det==1): ok+=1
            else: bad+=1
print('cells tested',tested,'agree',ok,'disagree/invalid',bad)
