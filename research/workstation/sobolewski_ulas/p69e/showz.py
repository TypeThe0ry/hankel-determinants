import sys
sys.path.insert(0,'/data/projects/math/sobolewski_ulas/paper_digits/supplement')
from identities import data
import sympy as sp
for b in (5,6):
    PD,KD,PZ,KZ,w=data(b,b-1)
    print(b);sp.pprint(PZ);sp.pprint(KZ);sp.pprint(w.T)
