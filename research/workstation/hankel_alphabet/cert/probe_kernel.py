from defs import *; from kernel import kernel
SP='/tmp/claude-0/s/220400077748/scratchpad/'
for name,m in [('h9',9),('h121',121)]:
    a=np.fromfile(SP+name+'.bin',np.uint8).reshape(4096,256)
    print(name,'zeros',int((a==0).sum()),'stuck',int((a==255).sum()))
    G=np.ascontiguousarray(a.T)  # rows = order n-1, cols = s
    for h in (4,8):
        tr,o,dc=kernel(G,h,h,maxstates=10**6)
        print('  mod',m,'(n,s) sample',h,'closed' if tr else 'not closed',len(o),dict(sorted(dc.items())))
    # even orders only, n=2t : compare to field wall index (t,s)
    E=np.ascontiguousarray(G[1::2]); 
    tr,o,dc=kernel(E,4,4,maxstates=10**6); print('  even orders only, sample 4','closed' if tr else 'not closed',len(o),dict(sorted(dc.items())))
for p in (3,11):
    W=np.load('/data/scratch/hk_wall_p%d_big.npy'%p,mmap_mode='r') if p==3 else np.load('wall_p3.npy')
    if p==11: continue
    G=np.ascontiguousarray(W[:128,:4096])
    tr,o,dc=kernel(G,4,4,maxstates=10**6); print('F_9 wall same-size window sample 4','closed' if tr else 'not closed',len(o),dict(sorted(dc.items())))
