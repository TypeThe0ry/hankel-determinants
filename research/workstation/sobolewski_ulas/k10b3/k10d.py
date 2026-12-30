exec(open('k10.py').read().split("bad=0")[0])
for q in range(2,120):
    if q%3==1: continue
    u=q//3
    d,S=DS('W3',q); e,eS=DS('W3',q+1); G=bord('W3',q)
    hA,TA=DS('H4',q+1); hB,TB=DS('H4',q); gm=bord('H4',q)
    if not(d and TB and e and TA): continue
    delta=q_(e,d); g=q_(G,d); Dl=q_(eS,e)-q_(S,d)
    r=q_(TA,c*delta*TB); beta=q_(hB,TB)-q_(hA,TA); ww=g*q_(gm,TB)
    t1,t2,t3=beta,-2*Dl,-2*ww/delta
    f=lambda z:'%+.4f'%float(z)
    print(q,q%3,u,'r',f(r),'beta',f(t1),'-2Dl',f(t2),'-2w/d',f(t3),'brk/(r+1)',f((t1+t2+t3)/(r+1)),'sgn d',1 if delta>0 else -1, 'th4q+1',f(q_(hA,TA)))
