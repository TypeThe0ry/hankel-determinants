exec(open('recgen.py').read().split("def dcl")[0].replace("print(","(lambda *a,**k:None)("))
import re
def rep(n):
    s=''
    while n: s=str(n%b)+s; n//=b
    return s or '0'
pat={(4,3):r'0|1\d*|2[12]*',(5,3):r'0|1\d*|22*',(5,4):r'0|[12]\d*|\d*2\d*|3[13]*'}[(b,a)]
bad=[n for n in range(1,N+1) if (HS[n][0]==0)!=bool(re.fullmatch(pat,rep(n-1)))]
print(b,a,N,'bad',len(bad),bad[:10])
