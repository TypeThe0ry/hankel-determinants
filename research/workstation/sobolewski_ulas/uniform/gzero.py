import os,sys
os.chdir('../note3/supplement'); exec(open('check_shift1315_b3.py').read().split('UM=27')[0])
for t_ in range(0,50): F['W%d'%t_]=(lambda tt:(lambda i,j:w(i+j+tt+1)))(t_)
data=[(t,n,bord('W%d'%t,n)!=0) for t in range(0,41) for n in range(0,100)]
def fam(a,b2):
    return lambda m,l: 3**(l-1)+a<=m%3**l<=3**l-3**(l-1)+b2
best=[]
for a in (0,1,2):
  for b2 in (-2,-1,0,1):
    for s1 in (-1,0,1):
      for s2 in (-1,0,1,2):
        inA=fam(a,b2)
        bad=sum(1 for t,n,nz in data if nz != (not any(inA(n+s1,l) and inA(n+t+s2,l) for l in range(1,7))))
        best.append((bad,a,b2,s1,s2))
best.sort(); print(best[:5],len(data))
