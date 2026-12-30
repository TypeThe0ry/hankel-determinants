# Referee 2: r3_indep_cert on the length-7 factors, cap 5000 (the hard (1,1,1,1,1,2) is expected to exceed it).
# facmap_9.pkl is the authors' own supplement file (trusted input).
import sys, pickle
sys.path.insert(0, '/data/projects/math/sobolewski_ulas/paper_roots/review2')
from r3_indep_cert import certify
m = pickle.load(open('/data/projects/math/sobolewski_ulas/paper_roots/supplement/facmap_9.pkl', 'rb'))
items = sorted([(k, v[0]) for k, v in m.items() if sum(v[0]) == 7], key=lambda kv: kv[1])
good = 0
for k, c in items:
    res = certify(k, c, R=100, maxstates=5000)
    if isinstance(res, dict) and res['ok']: good += 1
    print(c, res, flush=True)
print('certified', good, 'of', len(items))
