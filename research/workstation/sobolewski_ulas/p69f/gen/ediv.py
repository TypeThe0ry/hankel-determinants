import sys
for b in range(5,11):
  for a in range(1,b):
    sys.argv=['x',str(b),str(a),'10']; g={}
    exec(open('fr2.py').read().split("def c(m):")[0],g)
    tabs=g['tabs']
    def Ecoef(r):
        C,C1=tabs[r][2],tabs[r][3]
        return [[C1[0][i][j]-C[0][i][j] for j in range(len(C[0][0]))] for i in range(len(C[0]))],C[1],C[2]
    def Acoef(r): return tabs[r][0]
    # E_2 divisible by d (x^0 coefficients zero) ; E_{b-1} divisible by dp (y^0 zero)
    E2,dx,dy=Ecoef(2); e2=all(v==0 for v in E2[0])
    Eb,dx,dy=Ecoef(b-1); eb=all(row[0]==0 for row in Eb)
    Az=[r for r in range(b) if all(v==0 for row in Acoef(r)[0] for v in row)]
    print(b,a,'E2|delta',e2,'Eb-1|delta+',eb,'A=0',Az,flush=True)
