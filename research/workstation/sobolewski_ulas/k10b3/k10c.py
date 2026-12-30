exec(open('k10.py').read().split("bad=0")[0])
F['H2']=lambda i,j:s(i+j+2)
for q in range(2,90,3):
    u=q//3
    P,Phi=P4(q,0)
    if not Phi: print(q,'Phi0'); continue
    V=q_(P,Phi)
    th43=th('H4',q+1) if DS('H4',q+1)[1] else None
    th42=th('H4',q) if DS('H4',q)[1] else None
    s1u=sig('W1',u) if DS('W1',u)[0] else None; s1v=sig('W1',u+1) if DS('W1',u+1)[0] else None
    s0v=sig('W',u+1) if DS('W',u+1)[0] else None
    thv=th('H1',u+1) if DS('H1',u+1)[1] else None
    print(q,u,'V',V,'V-th43',(V-th43) if th43 is not None else None,'V-th42',(V-th42) if th42 is not None else None,'s1u',s1u,'s1v',s1v,'s0v',s0v)
