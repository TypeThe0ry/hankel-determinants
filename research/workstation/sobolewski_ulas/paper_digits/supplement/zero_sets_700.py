# Direct zero sets (modulo two primes) for (4,1), (5,1), (5,2), n<=N.  Usage: python zero_sets_700.py 700
import sys
sys.path.insert(0,__import__('os').path.dirname(__file__) or '.')
from zero_sets import zeroset
for b,a in [(4,1),(5,1),(5,2)]:
    Z=zeroset(b,a,int(sys.argv[1])); print(b,a,len(Z),Z,flush=True)
