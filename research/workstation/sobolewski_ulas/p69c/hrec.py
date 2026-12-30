# H-recursion for binary block 11 via 2x2 matrices; compare with direct det H_n
import flint, sys
N=int(sys.argv[1])
def c(m):
    s=bin(m)[2:]; return sum(1 for i in range(len(s)-1) if s[i:i+2]=='11')
d=lambda m:c(m+1)-c(m)
Q=flint.fmpq_mat
def G_of(M,n):
    Mi=M.inv(); B=Q(n,2,[x for i in range(n) for x in (1,i%2)])
    return B.transpose()*Mi*B
K=Q(2,2,[0,1,1,-2]); I2=Q(2,2,[1,0,0,1]); E=-2*K
DD={}
for q in range(1,N//2+1):
    D=Q(q,q,[d(i+j) for i in range(q) for j in range(q)]); dl=D.det()
    DD[q]=(dl, G_of(D,q) if dl!=0 else None)
# H state: (detH, G_H) for small n directly
HS={}
def direct(n):
    H=Q(n,n,[c(i+j) for i in range(n) for j in range(n)]); dh=H.det()
    return dh,(G_of(H,n) if dh!=0 else None)
bad=0; skipped=[]
for n in range(1,N+1):
    if n<8: HS[n]=direct(n); continue
    q,r=divmod(n,2); n0=q+r
    dl,GD=DD[q]; dh0,GH=HS[n0]
    if GD is None or GH is None: HS[n]=direct(n); skipped.append(n); continue
    A=I2+E*GD; detZ=dl*A.det()
    GZ=GD*A.inv()
    C=K*GZ*K
    Bm=I2-C*GH; dh=detZ*dh0*Bm.det()
    if Bm.det()==0 or detZ==0: HS[n]=(dh,None); continue
    GS=GH*Bm.inv()                         # B^T S^{-1} B
    # new G for H_n w.r.t. (e0,e1): S^{-1} part and Z part; R=B K B^T
    # e0^T M^-1 e0 = 1^T S^-1 1 = GS[0,0]
    # e0^T M^-1 e1 = -1^T S^-1 R Z^-1 1 = -(GS K GZ)[0,0]
    # e1^T M^-1 e1 = 1^T Z^-1 1 + 1^T Z^-1 R^T S^-1 R Z^-1 1 = GZ[0,0] + (GZ K GS K GZ)[0,0]
    a=GS[0,0]; b=-(GS*K*GZ)[0,0]; g=GZ[0,0]+(GZ*K*GS*K*GZ)[0,0]
    HS[n]=(dh,Q(2,2,[a,b,b,g]))
    if n<=200:
        dd,Gd=direct(n); bad+= (dd!=dh) or (Gd is not None and Gd!=HS[n][1])
print('bad',bad,'direct fallbacks',skipped)
print('zeros',[n for n in HS if HS[n][0]==0])
# stats
import math
fz=[];fh=[]
for n in range(12,N+1):
    q,r=divmod(n,2); n0=q+r; dl,GD=DD[q]; dh0,GH=HS[n0]
    if GD is None or GH is None: continue
    A=I2+E*GD; GZ=GD*A.inv(); C=K*GZ*K
    fz.append((float(A.det()),q)); fh.append((float((I2-C*GH).det()),n))
print('detA range',min(fz),max(fz)); print('detB range',min(fh),max(fh))
print('detA sign neg', sum(1 for x in fz if x[0]<0), len(fz)); print('detB small',sorted(fh,key=lambda t:abs(t[0]))[:8])
