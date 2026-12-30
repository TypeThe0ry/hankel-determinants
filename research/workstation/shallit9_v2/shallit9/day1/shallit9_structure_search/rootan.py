import pickle, statistics as st
from flint import fmpq
R=pickle.load(open('AB_3_100.pkl','rb'))
print('n  #B0  minroot maxroot  #r>3  #r>4 #r>4.5  closest-to-5   (windows k)')
glob=[]
for n in sorted(R):
    rows=R[n]
    rs=[(float(fmpq(-A,B)),k,w) for k,w,A,B in rows if B!=0]
    nb0=sum(1 for k,w,A,B in rows if B==0)
    zA=sum(1 for k,w,A,B in rows if A==0)
    v=[x[0] for x in rs]
    near=sorted(rs,key=lambda x:abs(x[0]-5))[0]
    for x in rs: glob.append((abs(x[0]-5),n,x[1],x[0]))
    if n%6==0 or n<8:
        print(n,nb0,zA,round(min(v),2),round(max(v),2),sum(x>3 for x in v),sum(x>4 for x in v),sum(x>4.5 for x in v),round(abs(near[0]-5),3),near[1])
glob.sort()
print('overall 12 closest to 5:',[(round(a,3),n,k) for a,n,k,r in glob[:12]])
