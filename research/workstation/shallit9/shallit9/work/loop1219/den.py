import pickle,math
R=pickle.load(open('HS_2_70.pkl','rb'))
def vp(x,p):
    v=0
    while x%p==0: x//=p; v+=1
    return v
for n in sorted(R):
    dens=[]; c2=0;c3=0;tot=0; gmax=0
    for k,H,S in R[n]:
        if S==0 or H==0: continue
        g=math.gcd(H,S); tot+=1
        dens.append(abs(S)//g); gmax=max(gmax,g)
        if vp(S,2)>vp(H,2): c2+=1
        if vp(S,3)>vp(H,3): c3+=1
    print(n,tot,'minden',min(dens),'log10 medden',round(math.log10(sorted(dens)[len(dens)//2]),1),'maxgcd',gmax,'frac v2(S)>v2(H)',round(c2/tot,2),'v3',round(c3/tot,2))
