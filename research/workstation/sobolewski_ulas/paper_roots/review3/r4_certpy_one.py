# Run the supplement's cert.py (unchanged, imported) on the factor of (2,1,1,1,1,2) with a larger state cap.
import sys
sys.argv = ['cert.py', 'x', '8', '80000']
sys.path.insert(0, '/data/projects/math/sobolewski_ulas/paper_roots/supplement')
import cert
res = cert.run((2, 2, 1, 1, 2, 2, 1), (2, 1, 1, 1, 1, 2), maxstates=80000)
print(res if isinstance(res, str) else {k: res[k] for k in ('states', 'unresolved', 'cycle', 'paths')})
