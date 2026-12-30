# decompose theta_n into per-level increments for a=b-3. usage: explore.py b N
import sys
sys.argv=[sys.argv[0],sys.argv[1],str(int(sys.argv[1])-3),sys.argv[2]]
src=open('../fastrec.py').read().split("HS={1:")[0]
exec(src)
D='0123456789abcdefghij'
def rep(n):
    s=''
    while n: s=D[n%b]+s; n//=b
    return s or '0'
HS={1:nz((c(0),1))}; INFO={1:[]}
odd=0
for n in range(2,N+1):
    q,r=divmod(n,b); n0=-(-n//b)
    C,E=ev(r,DS[q],DS[q+1])[1]
    h,s=HS[n0]; HS[n]=nz((C*h-E*s,C*s))
    if C!=0 and s!=0:
        INFO[n]=INFO[n0]+[(r,-E/C)]
    else:
        INFO[n]=None
import pickle
pickle.dump((HS,INFO,DS),open(f'ex{b}.pkl','wb'))
