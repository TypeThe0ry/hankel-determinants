import sys
from zs import zeroset
for b,a,N in [(4,1,400),(4,2,400),(5,1,400),(5,2,400),(7,1,400),(7,2,400),(7,3,300),(7,4,300),(8,1,300),(9,1,300),(9,2,300)]:
    Z=zeroset(b,a,N); print(b,a,N,len(Z),Z[:30],flush=True)
