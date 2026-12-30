import sys
b,a,N=sys.argv[1:4]
sys.argv=['x',b,a,N]
src=open('fr2.py').read().split("D='0123")[0]
exec(src)
pos=neg=o=s0=0
for n in range(2,N+1):
    h,s=HS[n]
    if s==0: s0+= (h!=0)
    elif h==0: o+=1
    elif h/s>0: pos+=1
    else: neg+=1
xs=[DS[q][0] for q in DS if DS[q][1]!=0]
print(b,a,'theta>0',pos,'theta<0',neg,'O',o,'S=0,det!=0',s0,'x range',float(min(xs)),float(max(xs)))
