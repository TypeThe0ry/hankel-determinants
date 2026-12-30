exec(open('red5.py').read().split('N=130')[0])
from flint import fmpq_mat
def MA(n0,n1,x):
    n=n0+n1; rows=[]
    for I in range(n):
        for J in range(n):
            if I<n0 and J<n0: v=H1(I,J)+x
            elif I<n0: v=1-c*W1(I,J-n0)
            elif J<n0: v=1-c*W1(I-n0,J)
            else: v=c*W1(I-n0,J-n0)
            rows.append(v)
    return fmpz_mat(n,n,rows).det()
for q in range(0,28):
    n0,n1=q+1,q
    M0=MA(n0,n1,0); E=MA(n0,n1,1)-M0
    d1,s1=DS(W1,q); e1,es1=DS(W1,q+1); g1=bord(W1,q)
    hA,TA=DS(H2,q+1); hB,TB=DS(H2,q); gm=gam(H2,q)
    # P^1_q(t)= D_q h_{q+1} + c D_{q+1} h_q + ((t+2-b)D_q - S_q/c) T_{q+1} + c((t+2-b) D_{q+1} - S_{q+1}/c) T_q - 2 G_q gamma_q
    def P(t): return d1*hA + c*e1*hB + ((t+2-b)*d1 - fmpq(s1,c))*TA + c*((t+2-b)*e1 - fmpq(es1,c))*TB - 2*g1*gm
    P0=P(0); PE=P(1)-P0
    r0=(fmpq(M0,P0) if P0 else None); rE=(fmpq(E,PE) if PE else None)
    assert (P0==fmpq(M0,c**q) and PE==fmpq(E,c**q)) or (P0==-fmpq(M0,c**q) and PE==-fmpq(E,c**q)),(q,r0,rE)
    # verify full det H5 via smallred formula
    d2,s2=DS(W2,q)
    n=3*q+1
    h5=mat(H5,n).det()
    val=(-c)**q*(d2*(M0+2*E)+fmpq(s2,c)*E)
    assert h5==val or h5==-val,(q,h5,val)
print('smallred-type formula for 3q+1 verified')
