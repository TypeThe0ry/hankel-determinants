import sys, itertools
exec(open('ba_steps.py').read().split("for rho in range(1,b):")[0])
names=['dq','tq','dq1','tq1']
for rho in range(1,b):
    for deg in (2,3):
        mons=list(itertools.combinations_with_replacement(range(4),deg))
        for which,name in ((0,'delta'),(1,'tau')):
            vals=[];basis=[]
            for q in range(1,QMAX+1):
                if GG[q]==0: continue
                n=b*q+rho; v=fmpq(DT[n][which])/fmpq(GG[q])**2
                var=[DT[q][0],DT[q][1],DT[q+1][0],DT[q+1][1]]
                row=[]
                for m in mons:
                    p=1
                    for i in m: p*=var[i]
                    row.append(p)
                vals.append(v); basis.append(row)
            for sgn in (0,1):
                vv=[v*(-1)**(sgn*(i+1)) for i,v in enumerate(vals)]
                co=fit(vv,basis)
                if co: print('rho=%d %s_n/G_q^2 %s= deg %d:'%(rho,name,'(-1)^q' if sgn else '',deg),' + '.join('%s*%s'%(c_,'*'.join(names[i] for i in m)) for c_,m in zip(co,mons) if c_!=0))
