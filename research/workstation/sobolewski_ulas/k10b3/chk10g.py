exec(open('k10.py').read().split("bad=0")[0])
F['H2']=lambda i,j:s(i+j+2)
import sympy as sp
ns={}; exec(open('sym10c.py').read().split("V=sp.factor")[0],ns)
syms=[ns[k] for k in ('th1','b','s','D','dl','r','W')]
Ex=ns['P']/ns['Phi']-ns['x']
R=lambda z: sp.Rational(int(z.p),int(z.q)) if hasattr(z,'p') else sp.Integer(int(z))
for u in range(1,30):
    q=3*u
    D1u,S1u=DS('W1',u); D1v,S1v=DS('W1',u+1); G1=bord('W1',u)
    hu,Tu=DS('H2',u); hv,Tv=DS('H2',u+1); gh=bord('H2',u)
    if not(D1u and D1v and Tu and Tv): continue
    P,Phi=P4(q,0)
    if not Phi: print(u,'Phi0'); continue
    dl=q_(D1v,D1u); gg=q_(G1,D1u); Dl=gg*gg/dl; r=q_(Tv,2*dl*Tu); bb=q_(hu,Tu)-q_(hv,Tv); W=gg*q_(gh,Tu)/dl
    val=Ex.subs(dict(zip(syms,[R(q_(hv,Tv)),R(bb),R(q_(S1u,D1u)),R(Dl),R(dl),R(r),R(W)]))).subs(ns['x'],0)
    print(u,u%3, R(q_(P,Phi))==sp.nsimplify(val), float(q_(P,Phi)))
print('---- compare')
for u in range(1,82):
    q=3*u
    D1u,S1u=DS('W1',u); D1v,S1v=DS('W1',u+1)
    hu,Tu=DS('H2',u); hv,Tv=DS('H2',u+1)
    if not(D1u and D1v and Tu and Tv) or u%3==2: continue
    P,Phi=P4(q,0)
    if not Phi: continue
    V=q_(P,Phi); th4a=th('H4',q+1); th4b=th('H4',q); thv=q_(hv,Tv); thu=q_(hu,Tu)
    print(u,u%3,'V-thA %.3f V-thB %.3f V-thhat_u+1 %.3f V-thhat_u %.3f'%tuple(float(z) for z in (V-th4a,V-th4b,V-thv,V-thu)))
