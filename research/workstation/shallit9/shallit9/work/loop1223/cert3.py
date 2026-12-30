import sys,time; sys.path.insert(0,'../loop1219')
exec(open('../loop1219/cert321.py').read().split('for b,e in')[0])
b,e,t0=int(sys.argv[1]),int(sys.argv[2]),int(sys.argv[3])
t=time.time(); L,r=run(b,e,t0); print(b,e,t0,'L',L,'rank',r,'ok' if r==L else 'DEP','%.0fs'%(time.time()-t),flush=True)
