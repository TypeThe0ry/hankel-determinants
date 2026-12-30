# Generates the Walnut command file bookB.txt stating Lemma book (and the case list) for a fixed base b.
import sys
b=int(sys.argv[1]); c=b-1; ms='msd_%d'%b
D='|'.join('[%d,0]'%d for d in range(b)); MID='|'.join('[%d,1]'%d for d in range(1,b-1))
L=[]
L.append('reg gdB%d %s %s "(%s)*(%s)(%s)*";'%(b,ms,ms,D,MID,D))
L.append('def iddB%d "?%s $gdB%d(x,p) & (E y y+1=x & $gdB%d(y,p))";'%(b,ms,b,b))
L.append('def ittB%d "?%s E y y+1=x & $gdB%d(y,p)";'%(b,ms,b))
L.append('def ihhB%d "?%s $iddB%d(p,x) & (E y y+1=x & $iddB%d(p,y))";'%(b,ms,b,b))
for X,pred in (('gg','gdB%d(a,p) & $gdB%d(b,p)'%(b,b)),('dd','iddB%d(p,a) & $iddB%d(p,b)'%(b,b)),('tt','ittB%d(p,a) & $ittB%d(p,b)'%(b,b)),('hh','ihhB%d(p,a) & $ihhB%d(p,b)'%(b,b))):
    L.append('def %sB%d "?%s E p $%s";'%(X,b,ms,pred))
g=lambda X,a,bb:'$%sB%d(%s,%s)'%(X,b,a,bb)
pnz=('q=0 | (~%s & ~%s) | ((~%s & ~%s) & ~(~%s & ~%s)) | ((~%s & ~%s) & ~(~%s & ~%s)) | (~%s & ~%s & ~%s & ~%s & ~%s & ~%s & ~%s)'%(
 g('gg','q','q+j'),g('dd','q','q+j+1'),
 g('dd','q','q+j'),g('hh','q+1','q+j+2'),g('dd','q+1','q+j+1'),g('hh','q','q+j+1'),
 g('dd','q+1','q+j+1'),g('hh','q','q+j+1'),g('dd','q','q+j'),g('hh','q+1','q+j+2'),
 g('dd','q','q+j'),g('hh','q+1','q+j+2'),g('dd','q+1','q+j+1'),g('hh','q','q+j+1'),g('tt','q','q+j+1'),g('tt','q+1','q+j+2'),g('dd','q','q+j+1')))
L.append('def pnzB%d "?%s %s";'%(b,ms,pnz))
inn=lambda kk,nn:'(~%s | ~%s)'%(g('tt',nn,nn+'+'+kk),g('hh',nn,nn+'+'+kk))
names=[]
for tau in range(b):
  mu=b-tau
  for rho in range(b):
    n='%d*q+%d'%(b,rho); nk='%d*q+%d*j+%d'%(b,b,rho+tau)
    hyp='~%s'%g('hh',n,nk)
    if rho==0: hyp='q>=1 & '+hyp
    if tau==0 and rho==1: hyp='(q>=1 | j>=1) & '+hyp
    cons=None
    if tau==0:
      if rho in (0,1): cons=['~'+g('dd','q','q+j'), inn('j','q+%d'%rho)]
      elif rho in (2,b-1): cons=['~'+g('gg','q','q+j')]
    else:
      if rho==0:
        cons=['~'+g('dd','q','q+j'), inn('j+1','q')]+(['~'+g('dd','q','q+j+1')] if tau>=2 else [])
      elif rho==1 or rho==mu:
        cons=['~'+g('dd','q','q+j+1'), '$pnzB%d(j,q)'%b]
        if rho==1 and mu>=2: cons.append('~'+g('dd','q','q+j'))
        if rho==mu and mu>=2: cons.append('~'+g('dd','q+1','q+j+1'))
      elif tau>=2 and rho==mu+1:
        cons=['~'+g('dd','q+1','q+j+1'),'~'+g('dd','q','q+j+1'),inn('j+1','q+1')]
      elif mu>=3 and rho in (2,mu-1):
        cons=['~'+g('gg','q','q+j'),'~'+g('dd','q','q+j+1')]
      elif tau>=3 and rho in (mu+2,b-1):
        cons=['~'+g('gg','q','q+j+1'),'~'+g('dd','q+1','q+j+1')]
    nm='b%dt%dr%d'%(b,tau,rho); names.append(nm)
    if cons is None:   # excluded residue: HH holds at level 1
      L.append('eval %s "?%s A j,q %s";'%(nm,ms,g('hh',n,nk)))
    else:
      L.append('eval %s "?%s A j,q (%s) => (%s)";'%(nm,ms,hyp,' & '.join(cons)))
open('bookB%d.txt'%b,'w').write('\n'.join(L)+'\n')
print(len(names),'statements')
