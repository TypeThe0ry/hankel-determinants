import pickle
from flint import nmod_mat
P=(1<<61)-1
res=pickle.load(open('morph.pkl','rb'))
surv=[r[0] for r in res if r[1]]
def fixed(m,N):
    w=[1]
    while len(w)<N: w=[c for x in w for c in m[x]]
    return w[:N]
def canon(w):
    mp={};out=[]
    for c in w:
        if c not in mp: mp[c]=len(mp)
        out.append(mp[c])
    return tuple(out)
ours=canon(fixed({1:(1,2),2:(2,3),3:(1,4),4:(3,2)},400))
def zf(w,NMAX,KMAX):
    for n in range(1,NMAX+1):
        for k in range(KMAX):
            M=nmod_mat(n,n,[w[k+i+j] for i in range(n) for j in range(n)],P)
            if M.det()==0: return (n,k)
    return None
import numpy as np
classes={}
for s in surv:
    m={i+1:s[i] for i in range(4)}
    w=fixed(m,1200)
    c=canon(w[:400])
    classes.setdefault(c,[]).append(s)
print('pattern classes among survivors',len(classes))
for c,ss in classes.items():
    s=ss[0]; m={i+1:s[i] for i in range(4)}
    w=fixed(m,1200)
    A=np.zeros((4,4),int)
    for i in range(4):
        for x in s[i]: A[x-1,i]+=1
    ev=sorted(abs(np.linalg.eigvals(A)))
    fr=[w[:1024].count(x)/1024 for x in (1,2,3,4)]
    z=zf(w,40,400)
    print(len(ss),s,'ours-pattern' if c==ours else '', 'distinct imgs',len(set(s))==4,'eig',[round(e,2) for e in ev],'freq',[round(f,3) for f in fr],'firstzero n<=40,k<400:',z)
