# test: every (n,k), n>=1,k>=0 is either predicted zero or on the frame of a predicted square (Pade coordinates (n, L=n+k-1))
import sys
b=int(sys.argv[1]); NM=int(sys.argv[2]); KM=int(sys.argv[3])
def intervals(l, upto):
    out=[];y=0
    while y*b**l<=upto:
        out.append((y*b**l+b**(l-1)+2, y*b**l+b**l-b**(l-1)-1)); y+=1
    return out
U=NM+KM+5
sq=[]
l=1
while b**(l-1)+2<=U:
    iv=[I for I in intervals(l,U) if I[0]<=I[1]]
    for I in iv:
        for J in iv:
            if J[1]>=I[0]: sq.append((I,(J[0]-1,J[1]-1)))
    l+=1
Z=set();F=set()
for I,J in sq:
    for n in range(I[0]-1,I[1]+2):
        for L in range(J[0]-1,J[1]+2):
            if I[0]<=n<=I[1] and J[0]<=L<=J[1]: Z.add((n,L))
            else: F.add((n,L))
unc=[(n,k) for n in range(1,NM) for k in range(0,KM) if (n,n+k-1) not in Z and (n,n+k-1) not in F]
clash=[(n,L-n+1) for (n,L) in F&Z if L-n+1>=0 and n>=1][:10]
print('b',b,'uncovered',len(unc),unc[:40]); print('frame/zero overlaps (k>=0):',clash)
