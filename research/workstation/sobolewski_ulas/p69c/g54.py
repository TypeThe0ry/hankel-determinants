exec(open('recgen.py').read().split("def dcl")[0].replace("print(","(lambda *a,**k:None)("))
def rep(n):
    s=''
    while n: s=str(n%b)+s; n//=b
    return s or '0'
Q=N//b
Zq=[q for q in range(1,Q) if DS[q]==(0,0)]
G=[q for q in range(0,Q) if DS[q+1][0]*DS[q][1]-DS[q][0]*DS[q+1][1]==0]
print('Zq',' '.join(rep(q) for q in Zq)[:900]); print('G',' '.join(rep(q) for q in G)[:900])
