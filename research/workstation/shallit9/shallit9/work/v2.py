import sys
sys.path.insert(0,'tools')
from seq import term
u=[term(i) for i in range(1<<14)]
def bareiss(M):
    n=len(M);M=[r[:] for r in M];sign=1;prev=1
    for c in range(n-1):
        if M[c][c]==0:
            s=next((r for r in range(c+1,n) if M[r][c]),None)
            if s is None:return 0
            M[c],M[s]=M[s],M[c];sign=-sign
        for i in range(c+1,n):
            for j in range(c+1,n):
                M[i][j]=(M[i][j]*M[c][c]-M[i][c]*M[c][j])//prev
        prev=M[c][c]
    return sign*M[n-1][n-1]
def v(h,p):
    c=0
    while h%p==0:h//=p;c+=1
    return c
for n in list(range(1,41))+[48,56,64]:
    L=2*n-1; ws={}
    for k in range(len(u)-L):
        w=tuple(u[k:k+L]); 
        if w not in ws: ws[w]=k
    vs=[]
    for w,k in ws.items():
        h=bareiss([list(w[i:i+n]) for i in range(n)]); assert h!=0
        vs.append((v(h,2),v(h,3)))
    print(n,len(ws),"v2 min/max",min(a for a,_ in vs),max(a for a,_ in vs),"v3 max",max(b for _,b in vs),flush=True)
