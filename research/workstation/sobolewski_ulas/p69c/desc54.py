exec(open('recgen.py').read().split("def dcl")[0].replace("print(","(lambda *a,**k:None)("))
def rep(n):
    s=''
    while n: s=str(n%b)+s; n//=b
    return s or '0'
Zs=set(n for n in range(1,N+1) if HS[n][0]==0)
L=[rep(n-1) for n in Zs if n>1]
cand=[s for s in L if s[0] in '34' and '2' not in s]
print(sorted(cand,key=lambda s:(len(s),s))[:120])
# check: those with lead 3/4 and no 2, nonzero
