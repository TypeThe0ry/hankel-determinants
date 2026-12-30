exec(open('k7f.py').read().split('Q=lambda')[0])
from sympy import factorint
for u in range(0,28):
    for rr in (4,5,7,8):
        n=9*u+rr
        q=n//3
        if not ((n%3==1 and need1(q)) or (n%3==2 and need2(q))): continue
        h=mat(H7,n).det()
        print(n,'u',u,'r9',rr,cls(u),factorint(int(h)))
