import sys; sys.path.insert(0,__import__('os').path.dirname(__import__('os').path.abspath(__file__)))
from lib import *
from levels import formula
bad=0;cnt=0
for b in [5,6,7]:
  for j in range(0,6):
    for tau in range(b):
      for q in range(0,3):
        for rho in range(b):
          n=b*q+rho
          if n<1: continue
          if formula(b,j,tau,q,rho)=='skip':
            r2=(rho+tau)%b; cnt+=1
            if not (3<=rho<=b-2 and 3<=r2<=b-2 and h(b*j+tau,n,b)==0): bad+=1
print('skip',cnt,'bad',bad)
