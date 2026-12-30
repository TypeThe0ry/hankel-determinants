import sympy as sp
ns={}; exec(open('sym10c.py').read().split("V=sp.factor")[0],ns)
V=ns['P']/ns['Phi']-ns['x']
for nm,base in (('thB',ns['thB']),('thhat_u',ns['th1']+ns['b']),('thhat_u+1',ns['th1'])):
    print(nm, sp.factor(sp.simplify(V-base)))
