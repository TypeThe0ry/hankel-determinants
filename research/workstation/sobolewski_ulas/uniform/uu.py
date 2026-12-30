import os,sys,json
os.chdir('../note3/supplement'); exec(open('check_shift1315_b3.py').read().split('UM=27')[0])
for t_ in range(0,60): F['W%d'%t_]=(lambda tt:(lambda i,j:w(i+j+tt+1)))(t_)
for m_ in range(1,60): F['H%d'%m_]=(lambda mm:(lambda i,j:s(i+j+mm)))(m_)
M1,M2,QM=int(sys.argv[1]),int(sys.argv[2]),int(sys.argv[3])
out=[]
for m in range(M1,M2+1):
  Wn='W%d'%(m-1); Hn='H%d'%m
  for q in range(0,QM):
    d,S=DS(Wn,q); e,eS=DS(Wn,q+1); hA,TA=DS(Hn,q+1); hB,TB=DS(Hn,q); G=bord(Wn,q); gm=bord(Hn,q)
    Phi=d*TA+c*e*TB
    if not(d and e and TA and TB and Phi and G): continue
    U=Q(TA*G*G,e*Phi); Ut=Q(c*TB*G*G,d*Phi); X1=Q(d*TA,Phi)
    out.append(dict(m=m,q=q,U=str(U),Ut=str(Ut),X1=str(X1),bp=str(Q(hB,TB)-Q(hA,TA)),sq=str(Q(S,d)),sq1=str(Q(eS,e)),thq=str(Q(hB,TB)),thq1=str(Q(hA,TA)),Y=str(Q(G*gm,Phi))))
json.dump(out,open('/data/projects/math/sobolewski_ulas/uniform/uu_%d_%d.json'%(M1,M2),'w'))
print(len(out))
