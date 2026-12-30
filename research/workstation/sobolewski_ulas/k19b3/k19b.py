import os,sys; os.chdir('../note3/supplement'); exec(open('check_shift1315_b3.py').read().split('UM=27')[0])
F['H3']=lambda i,j:s(i+j+3); F['H7']=lambda i,j:s(i+j+7); F['W6']=lambda i,j:w(i+j+7); F['W7']=lambda i,j:w(i+j+8); F['W3']=lambda i,j:w(i+j+4)
def P7(q,x,mu):
    d,S=DS('W6',q); e,eS=DS('W6',q+1); G=bord('W6',q)
    hA,TA=DS('H7',q+1); hB,TB=DS('H7',q); gm=bord('H7',q)
    P=d*hA+c*e*hB+((x+2*mu-3)*d-Q(mu*mu*S,c))*TA+c*((x+2*mu-3)*e-Q(mu*mu*eS,c))*TB-2*mu*G*gm
    return P, d*TA+c*e*TB
def win(n,a,b): return any(inD(m) for m in range(n+a,n+b+1))
stats={}
QM=int(sys.argv[1])
for q in range(0,QM):
    u,rp=divmod(q,3); pp=u%3
    for mu,x0 in ((2,1),(1,2)):
        need = win(3*q+1,-2,19) or win(3*q+2,-2,19) if mu==2 else win(3*q+1,-2,20)
        if not need: continue
        P0,Ph=P7(q,0,mu)
        key=(mu,rp,pp)
        if Ph==0:
            v=('Phi0', P0!=0)
        else:
            v=Q(P0,Ph)  # value at x=0
        stats.setdefault(key,[]).append((q,v))
for k in sorted(stats):
    L=stats[k]; nums=[v for q,v in L if not isinstance(v,tuple)]; z=[(q,v) for q,v in L if isinstance(v,tuple)]
    print(k,'n',len(L),'min P/Phi at x=0:',(float(min(nums)) if nums else None),'Phi=0 cases',z[:6])
