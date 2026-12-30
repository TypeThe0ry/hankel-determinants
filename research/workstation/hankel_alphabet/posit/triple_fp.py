import sys,collections,ast,subprocess
sys.path.insert(0,'src'); sys.path.insert(0,'posit')
exec(open('posit/triple.py').read().split('random.seed(1)')[0])
from dbl_eval import det
T2=[]
for l in open('posit/triple.txt'):
    l=l.strip()
    if l.startswith('(('): T2.append(ast.literal_eval(l))
small=[t for t in T2 if t[1]<=6]
print(len(T2),'listed (first 40 printed only)')
# regenerate full T2 list cheaply for small-value fixed points: brute over rules with alpha0=0
