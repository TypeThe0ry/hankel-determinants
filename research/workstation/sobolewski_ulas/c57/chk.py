import re, sys
def runs(N):
    s=bin(N)[2:]; return [len(m.group()) for m in re.finditer(r'0+|1+',s)]  # from top
def nonvan(n,d):
    if n<2: return None
    r=runs(n-1)
    if all(x<d for x in r): return True
    big=[i for i,x in enumerate(r) if x>=d]
    if len(big)!=1: return False
    i=big[0]
    if r[i]!=d: return False
    return i==len(r)-1 or i==len(r)-2      # d-run lowest, or followed by one run (length<d automatically)
def inA(n,d):
    for l in range(d+1, n.bit_length()+2):
        k,r=divmod(l,d)
        if r==0: k,r=k-1,d
        if k<1: continue
        z=(2**r*(2**(k*d)-1))//(2**d-1) - (2 if r<d else 1)
        # n in [2^l s - z -1, 2^l s + z +1], s odd
        for s in range(max(1,(n-z-1)//2**l - 1), (n+z+1)//2**l + 2):
            if s%2 and 2**l*s - z <= n <= 2**l*s + z + 1: return True
    return False
if __name__=="__main__":
  pass
bad=0
for d in range(2,7):
    for n in range(2,1<<14):
        if nonvan(n,d) == inA(n,d): bad+=1; 
        if bad and bad<5 and nonvan(n,d)==inA(n,d): print('mismatch',d,n,bin(n-1),nonvan(n,d))
print('mismatches',bad)
