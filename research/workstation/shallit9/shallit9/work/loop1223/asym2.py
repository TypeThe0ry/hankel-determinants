import math,random
exec(open('gapopt.py').read().split('for allowed,name')[0].replace("int(sys.argv[1]) if len(sys.argv)>1 else 131072","131072"))
base=131072
c0=[(16,4),(32,6),(64,9),(128,14),(256,21),(512,30),(1024,43),(2048,62)]
for name,cs in [('<=2048',c0),('+4096',c0+[(4096,88)]),('+8192',c0+[(4096,88),(8192,126)])]:
    for lo in [40,48,56,64]:
        worst=9
        for i in range(4000):
            n=int(2**(lo+i/4000)); al,_=alpha(n,cs); worst=min(worst,al)
        print(name,'n in [2^%d,2^%d]: min alpha %.5f gap %.5f'%(lo,lo+1,worst,2/worst-1))
