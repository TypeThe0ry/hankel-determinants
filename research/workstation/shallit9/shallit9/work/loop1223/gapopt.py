# per-n best rank ratio from r321 construction (constraints as in alpha_table.py / R321_REVIEW), base = verified order
import math,sys
base=int(sys.argv[1]) if len(sys.argv)>1 else 131072
certs=[]
for b in [16,32,64,128,256,512,1024,2048]:
    e=max(e for e in range(1,200) if (e+1)*(e+2)//2<=b); certs.append((b,e))
def alpha(n,allowed):
    best=(0,None)
    for b,e in allowed:
        L=(e+1)*(e+2)//2; r=e*(e+1)//2
        for ls in range(0,62):
            s=1<<ls
            if s<e: continue
            A=(L-1)*(e-1)+2*e*(s-1); G=L*(e-1)+2*e*(s-1)
            U=math.ceil(A/s); H=1+math.ceil(G/s); Hp=H-(e-1)
            over=max(Hp+U+1,e)
            B=b*s; Q=n//B
            if Q-U-1>base: continue   # parent orders must be verified
            q=Q-over
            if q<=0: continue
            al=r*s*q/n
            if al>best[0]: best=(al,(b,e,s,Q,q))
    return best
for allowed,name in [([(16,4)],'only (16,4)'),([(16,4),(256,21),(2048,62)],'3 verified certs'),(certs,'all b<=2048')]:
    worst=(0,0,None)
    n=base+1
    while n<2**70:
        al,info=alpha(n,allowed)
        k=2/al-1 if al>0 else 1e9
        if k>worst[0]: worst=(k,n,info)
        n=int(n*1.01)+1
    print(name,'base',base,': sup gap',round(worst[0],4),'at n~2^%.2f'%math.log2(worst[1]),worst[2])
print('profile base',base)
allc=certs
for n in [base+1,int(base*1.5),base*2,base*4,base*16,2**26,2**30,2**38,2**44,2**52]:
    al,info=alpha(n,allc); print(' n=2^%.2f alpha %.4f gap %.4f'%(math.log2(n),al,2/al-1),info)
