import sys
LF=6100
seqs={}
for l in open('dbl/seqs.txt'):
    n,k,s=l.split(); seqs[n]=s
def build(line):
    w=line.split(); name=w[2]; cod=list(map(int,w[4].split('=')[1].split(','))); kap=int(w[5].split('=')[1])
    s=seqs[name]; f=[cod[int(c)] for c in s]; e=[]
    for j,x in enumerate(f): sg=-1 if j&1 else 1; e+= [sg*kap, sg*x]
    return name,cod,kap,f,e
def det(M):
    n=len(M); M=[r[:] for r in M]; sign=1; prev=1
    for k in range(n-1):
        if M[k][k]==0:
            sw=next((r for r in range(k+1,n) if M[r][k]),None)
            if sw is None: return 0
            M[k],M[sw]=M[sw],M[k]; sign=-sign
        for i in range(k+1,n):
            for j in range(k+1,n): M[i][j]=(M[i][j]*M[k][k]-M[i][k]*M[k][j])//prev
        prev=M[k][k]
    return sign*M[n-1][n-1]
if __name__=='__main__':
    lines=[l for l in open(sys.argv[1]) if l.startswith('F2PASS')]
    import collections; cnt=collections.Counter(); best=[]
    for l in lines:
        name,cod,kap,f,e=build(l); nv=len(set(e)); cnt[nv]+=1
        if nv<=6: best.append((nv,l.strip()))
    print('true #values of e among F2 survivors:',sorted(cnt.items()))
    for nv,l in sorted(best)[:8]: print(nv,l)
    # exact spot check on first <=6 survivor
    nv,l=sorted(best)[0]; name,cod,kap,f,e=build(l)
    z=0
    for i in range(40):
        for n in range(1,16):
            if det([[e[i+r+t] for t in range(n)] for r in range(n)])==0: z+=1
    print('exact check i<40,n<=15 zeros:',z,'for',l)
