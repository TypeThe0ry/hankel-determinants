exec(open('recgen.py').read().split("def dcl")[0].replace("print(","(lambda *a,**k:None)("))
def rep(n):
    s=''
    while n: s=str(n%b)+s; n//=b
    return s or '0'
Z=[n for n in range(1,N+1) if HS[n][0]==0]
print(len(Z)); print(' '.join(rep(n-1) for n in Z)[:3000])
Zq=[q for q in DS if DS[q]==(0,0)]; print('Zq',len(Zq),' '.join(rep(q) for q in sorted(Zq))[:600])
