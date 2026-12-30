# Tripling analogue. Rule: carrier residue a0; e_{3j+a0} = eps_{a0}(j)*(alpha0 + beta*f_j); other residues e_{3j+a} = eps_a(j)*alpha_a.
# eps_a(j) in {1, (-1)^j, period-3 patterns}. T1: constant sign in all 9 (shift mod 3, order mod 3) classes for random f.
# T2: self-similar fixed point f=e (values bounded): integer wall n<=60,i<=600 then n<=1000,i<=10000 (bin/ewall).
import sys, random, itertools, subprocess, collections
sys.path.insert(0,'src')
from dbl_eval import det
EPS={'1':lambda j:1,'alt':lambda j:(-1)**j,'p3a':lambda j:(1,1,-1)[j%3],'p3b':lambda j:(1,-1,-1)[j%3],'p3c':lambda j:(1,-1,1)[j%3]}
def build(rule,f,L):
    a0,al0,beta,consts,eps=rule
    e=[0]*L
    for j in range(L//3):
        for a in range(3):
            v = al0+beta*f[j] if a==a0 else consts[a]
            e[3*j+a]=EPS[eps[a]](j)*v
    return e
def fixed(rule,L):
    # f=e: iterate from e_0 determined by residue-0 rule
    e=[None]*L; a0,al0,beta,consts,eps=rule
    e0=None
    if a0!=0: e0=EPS[eps[0]](0)*consts[0]
    else:
        # e_0 = eps(0)*(al0+beta*e_0) -> solve
        s=EPS[eps[0]](0)
        if 1-s*beta==0: return None
        if (s*al0)%(1-s*beta): return None
        e0=s*al0//(1-s*beta)
    e[0]=e0
    for m in range(1,L):
        j,a=divmod(m,3)
        e[m]=EPS[eps[a]](j)*((al0+beta*e[j]) if a==a0 else consts[a])
    return e
random.seed(1)
F=[[random.choice([-4,-3,-2,-1,1,2,3,4]) for _ in range(80)] for _ in range(3)]
rules=[]
for a0 in range(3):
  for al0 in (-2,-1,0,1,2):
    for beta in (1,-1):
      for ca in itertools.product((-2,-1,1,2),repeat=2):
        for eps in itertools.product(EPS.keys(),repeat=3):
          consts=[0,0,0]; k=0
          for a in range(3):
            if a!=a0: consts[a]=ca[k]; k+=1
          rules.append((a0,al0,beta,tuple(consts),eps))
print(len(rules),'rules',flush=True)
T1=[]; T2=[]
for r in rules:
    # T2 first (cheap): fixed point
    e=fixed(r,13000)
    if e is not None and 0 not in e[:13000]:
        ew=subprocess.run(['./bin/ewall','60','600'],input=' '.join(map(str,e)),capture_output=True,text=True).stdout
        if ew.startswith('NONZERO'):
            ew2=subprocess.run(['./bin/ewall','1000','10000'],input=' '.join(map(str,e)),capture_output=True,text=True).stdout
            T2.append((r,len(set(e)),ew2.split()[0]))
print('T2 fixed points passing n<=60,i<=600:',len(T2))
for x in T2[:40]: print('  ',x)
# T1 on a subsample of rules with eps restricted (sign test, small)
cnt=0
for r in rules:
    if r[4][0] not in ('1','alt') or r[4][1] not in ('1','alt') or r[4][2] not in ('1','alt'): continue
    ok=True; signs={}
    for f in F:
        e=build(r,f,240)
        for i in range(27):
            for n in range(1,10):
                d=det([[e[i+x+y] for y in range(n)] for x in range(n)])
                s=(d>0)-(d<0); k=(i%3,n%3)
                if s==0 or signs.setdefault(k,s)!=s: ok=False; break
            if not ok: break
        if not ok: break
    cnt+=1
    if ok: T1.append(r)
print('T1 tested',cnt,'rules (eps in {1,alt}); all 9 classes constant sign for 3 random f:',len(T1))
for x in T1[:20]: print('  ',x)
