import sys; sys.path.insert(0,'../loop1219')
import importlib.util
src=open('../loop1219/cert321.py').read().split('for b,e in')[0]
exec(src)
for b,e in ((32,6),(64,9),(128,14)):
    for t0 in (2,12345):
        L,r=run(b,e,t0); print(b,e,t0,L,r,'ok' if r==L else 'DEP',flush=True)
