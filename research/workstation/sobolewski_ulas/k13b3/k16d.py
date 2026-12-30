exec(open('k16a.py').read().split('bad=0')[0])
exec(open('../note3/supplement/check_shift1315_b3.py').read().split('cnt=0')[0].split('def hats(u):')[1].join(['def hats(u):','']) if False else '')
def hats(u):
    D1u,S1u=DS('W1',u); D1v,S1v=DS('W1',u+1); G1=bord('W1',u)
    hu,Tu=DS('H2',u); hv,Tv=DS('H2',u+1); gh=bord('H2',u)
    D2u,S2u=DS('W2',u); D2v,S2v=DS('W2',u+1)
    H=dict(s=Q(S1u,D1u) if D1u else None, sp=Q(S1v,D1v), t=Q(S2u,D2u), tp=Q(S2v,D2v) if D2v else None, th1=Q(hv,Tv))
    if D1u and Tu:
        dl=Q(D1v,D1u); gg=Q(G1,D1u)
        H.update(r=Q(Tv,Tu)/(c*dl), D=gg*gg/dl, th0=Q(hu,Tu), W=gg*Q(gh,Tu)/dl); H['be']=H['th0']-H['th1']
    return H
bad=0;n_=0
for u in range(2,24):
    for rp in range(3):
        if not (inD(u) or inD(u+1) or (rp>0 and inD(u+2))): continue
        q=3*u+rp; H=hats(u)
        for mu in (1,2):
            P,Ph=P6(q,Q(0),mu)
            if Ph==0: print('Phi0',u,rp); continue
            V=Q(P,Ph)
            if rp==1: f=H['th1']+(H['t']-H['sp'])/2+3*mu-Q(7,2)-Q(mu*mu,2)
            elif rp==2: f=H['th1']+(H['tp']-H['sp'])/2+3*mu-Q(7,2)-Q(mu*mu,2)
            else:
                MM=1+H['s']+2*H['t']; Mp=1+H['sp']+2*H['t']
                f=2*mu-3-Q(mu*mu,2)*(1-1/MM)+H['th1']+Q(3,2)*H['t']+(Mp*H['be']-Q(mu*mu,2)*H['D']/MM-mu*H['W'])/(MM*H['r']+Mp)
            n_+=1
            if f!=V: bad+=1; print('bad',u,rp,mu,float(V),float(f))
print('bad',bad,'of',n_)
