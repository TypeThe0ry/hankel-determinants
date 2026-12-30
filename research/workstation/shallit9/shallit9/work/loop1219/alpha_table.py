import math
def best(b,e,base):
    L=(e+1)*(e+2)//2; r=e*(e+1)//2; assert L<=b
    out=None
    for ls in range(0,40):
        s=1<<ls
        if s<e: continue
        A=(L-1)*(e-1)+2*e*(s-1); G=L*(e-1)+2*e*(s-1)
        U=math.ceil(A/s); H=1+math.ceil(G/s); Hp=H-(e-1)
        over=max(Hp+U+1,e)
        # Q in [Q0,2Q0-1], parent order q+Hp<=Q-U-1 <= base  -> Q0 = (base+1)//2 roughly, need 2Q0-1-U-1<=base
        Q0=(base+U+2)//2
        if Q0<=over+1: continue
        alpha=(r/b)*(1-(over+1)/Q0)
        B=b*s; N=B*Q0
        if out is None or alpha>out[0]+1e-12: out=(alpha,N,s,U,Hp,Q0)
    return out
for base in (32768,131072):
    for b,e in ((16,4),(256,21),(2048,62),(4096,88),(8192,126),(16384,179),(65536,360)):
        al,N,s,U,Hp,Q0=best(b,e,base)
        print('base %6d  b %5d e %3d  r/b %.4f  alpha_b %.4f  gap 2/a-1 = %.4f  valid for n >= 2^%.1f  (s=%d U=%d H\'=%d Q0=%d)'%(base,b,e,e*(e+1)/2/b,al,2/al-1,math.log2(N),s,U,Hp,Q0))
