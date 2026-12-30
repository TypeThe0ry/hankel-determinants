from common import *
for b in (3,4,5):
    ex=[]
    for j in range(200):
        for q in range(1,200):
            k=b*j+b-1; n=b*q+1
            if XY('H','H',n,n+k,b): continue
            if XY('D','D',q,q+j,b): ex.append((j,q))
    print(b,len(ex),ex[:5])
