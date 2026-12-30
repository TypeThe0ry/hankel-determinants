# Certificate search (cert3.run) for the factor of one primitive composition, with a given state cap.
# Usage: python cert3_one.py facmap_9.pkl 1,1,1,2,1,2 400000
import sys, pickle, time
fm, comp, cap = sys.argv[1], tuple(int(a) for a in sys.argv[2].split(',')), int(sys.argv[3])
sys.argv = ['cert3.py']
exec(open('cert3.py').read().split("if __name__")[0])
m = pickle.load(open(fm, 'rb'))
for k, v in m.items():
    if v[0] == comp:
        t0 = time.time(); print(v[0], run(k, v[0], maxstates=cap), round(time.time() - t0, 1), flush=True)
