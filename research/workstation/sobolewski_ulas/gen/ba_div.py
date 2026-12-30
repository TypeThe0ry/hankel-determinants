import sys
from math import gcd
exec(open('ba_steps.py').read().split("def fit")[0])
from sympy import factorint
for rho in range(1,b):
    print('rho',rho)
    for q in range(1,9):
        n=b*q+rho; D,T=DT[n]
        print('  q=%d n=%d delta_n=%s tau_n=%s | G_q=%s G_q+1=%s dq=%s tq=%s dq1=%s tq1=%s'%(q,n,dict(factorint(D)) ,dict(factorint(T)),GG[q],GG[q+1],DT[q][0],DT[q][1],DT[q+1][0],DT[q+1][1]))
