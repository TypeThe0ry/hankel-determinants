import math
base=131072
def lim(b,e):
    L=(e+1)*(e+2)//2; r=e*(e+1)//2; best=0
    for ls in range(10,62):
        s=1<<ls
        A=(L-1)*(e-1)+2*e*(s-1); G=L*(e-1)+2*e*(s-1)
        U=-(-A//s); H=1-(-G//s); Hp=H-(e-1); over=max(Hp+U+1,e)
        Q=base+U+1; best=max(best,(r/b)*(Q-over)/Q)
    return best
for b,e in [(2048,62),(4096,88),(8192,126),(16384,179)]:
    a=lim(b,e); print(b,e,'alpha_inf %.5f gap %.5f'%(a,2/a-1))
