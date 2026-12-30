import sys; sys.path.insert(0,'tools')
from seq import prefix
a=bytes(prefix(1<<20))
bad=[]
for m in list(range(3,60))+[100,127,128,129,200,255,256,257,300,500,511,512,513,800,1000]:
    s={a[i:i+m] for i in range(len(a)-m)}
    if len(s)!=7*m-7: bad.append((m,len(s)))
print("p(m)=7m-7 mismatches:",bad)
