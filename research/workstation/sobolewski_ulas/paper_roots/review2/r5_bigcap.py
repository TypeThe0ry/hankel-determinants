# Referee 2: run the authors' cert.run (unmodified, imported) on the two uncertified factors with a larger state cap.
import sys, time
sys.argv = ['cert.py']
sys.path.insert(0, '/data/projects/math/sobolewski_ulas/paper_roots/supplement')
import cert
cap = int(sys.argv[1]) if len(sys.argv) > 1 else 100000
for k, c in [((2,3,3,3,3,2,1), (1,1,1,1,2)), ((2,1,2,1,2,1,1), (1,1,1,1,1,2))]:
    t0 = time.time(); res = cert.run(k, c, maxstates=150000)
    print(c, res if isinstance(res, str) else {x: res[x] for x in res}, round(time.time()-t0), 's', flush=True)
