import sys; sys.path.insert(0,'.')
from h import *
import pickle, collections
a=seq(1<<15)
(wins,)=pickle.load(open('win.pkl','rb'))
def v2(x):
    x=abs(int(x)); c=0
    if x==0: return 'Z'
    while x%2==0: x//=2; c+=1
    return c
def show(n0,m0,g,ts=(0,2,4,-2)):
    for t in ts:
        b=[c+t for c in a[:m0+g+n0+g+50]]
        print('  t=%d'%t)
        for n in range(n0-1,n0+g+1):
            print('    n=%3d'%n,' '.join('%2s'%v2(hank(b,n,m-n+1).det()) for m in range(m0-1,m0+g+1)))
print('window containing (11,189): top n=9, m_left=196, side 6'); show(9,196,6)
# valuations of S too for t=0
print(' v2(S) in same window:')
for n in range(8,16):
    print('    n=%3d'%n,' '.join('%2s'%v2(HS(a,n,m-n+1)[1]) for m in range(195,203)))
same=[w for w in wins if w[0]==9 and w[2]==6][:400]
# distinct valuation patterns among all windows of this type for t=0 and t=2; any zeros at t=2?
pat=collections.Counter()
for n0,m0,g,ok in same:
    key=[]
    for t in (0,2):
        b=[c+t for c in a[:m0+60]]
        key.append(tuple(v2(hank(b,n,m-n+1).det()) for n in range(n0,n0+g) for m in range(m0,m0+g)))
    pat[tuple(key)]+=1
print('type (9,side 6): #windows',len(same),'distinct (t=0,t=2) valuation patterns',len(pat))
for key,cnt in pat.most_common():
    print(' count',cnt)
    for t,kk in zip((0,2),key):
        print('   t=%d'%t,[ ' '.join(str(v) for v in kk[i*6:(i+1)*6]) for i in range(6)])
