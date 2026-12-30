# which coefficient polynomials vanish identically, all a, given b
import sys
b0=int(sys.argv[1])
out=[]
for a in range(1,b0):
    sys.argv=['x',str(b0),str(a),'10']
    g={}
    exec(open('../fastrec.py').read().split("def c(m):")[0],g)
    tabs=g['tabs']
    def iszero(fr): return all(v==0 for row in fr[0] for v in row)
    def diffzero(f1,f2): return all(f1[0][i][j]==f2[0][i][j] for i in range(len(f1[0])) for j in range(len(f1[0][0])))
    Az=[r for r in range(b0) if iszero(tabs[r][0])]
    Bz=[r for r in range(b0) if diffzero(tabs[r][0],tabs[r][1])]
    Cz=[r for r in range(b0) if iszero(tabs[r][2])]
    Ez=[r for r in range(b0) if diffzero(tabs[r][2],tabs[r][3])]
    print(f'b={b0} a={a} k={b0-a}: A=0 {Az} B=0 {Bz} C=0 {Cz} E=0 {Ez}',flush=True)
