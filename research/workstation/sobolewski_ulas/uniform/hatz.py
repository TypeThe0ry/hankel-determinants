import os,sys,json; os.chdir('../note3/supplement'); exec(open('check_shift1315_b3.py').read().split('UM=27')[0])
for t in range(0,40): F['W%d'%t]=(lambda tt:(lambda i,j:w(i+j+tt+1)))(t)
for m in range(1,100): F['H%d'%m]=(lambda mm:(lambda i,j:s(i+j+mm)))(m)
recs=[(2,2),(2,5),(2,8),(5,2),(5,5),(5,8),(8,2),(8,8),(11,2),(11,11),(2,17),(5,14)]
common=None
for m,q in recs:
    zs=set()
    for r in range(-3,6):
        for sft in range(-2,6):
            k=3*(m-1)+r; n=3*q+sft
            if k<1 or n<1: continue
            h,T=DS('H%d'%k,n)
            if h==0: zs.add(('h',r,sft))
            if T==0: zs.add(('T',r,sft))
            if T!=0 and h!=0 and Q(h,T)<=1: zs.add(('th<=1',r,sft))
    common=zs if common is None else common&zs
    print(m,q,len(zs),flush=True)
print(sorted(common))
