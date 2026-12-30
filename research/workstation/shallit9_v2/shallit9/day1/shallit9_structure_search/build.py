import sys, pickle, time
sys.path.insert(0,'/tmp/s9/shallit9/tools')
from seq import prefix
from flint import fmpz_mat
NMAX=int(sys.argv[1])
a=prefix(110*NMAX+10)
data={}
t=time.time()
for n in range(1,NMAX+1):
    L=2*n-1
    seen={}
    for k in range(0,len(a)-L):
        w=tuple(a[k:k+L])
        if w not in seen: seen[w]=k
    # only trust if count == 14n-14 (n>=3)
    rows=[]
    for w,k in seen.items():
        M=fmpz_mat(n,n,[w[i+j] for i in range(n) for j in range(n)])
        rows.append((k,w,int(M.det())))
    rows.sort()
    data[n]=rows
    print(n,len(rows),14*n-14,round(time.time()-t,1),flush=True)
pickle.dump(data,open(f'data{NMAX}.pkl','wb'))
