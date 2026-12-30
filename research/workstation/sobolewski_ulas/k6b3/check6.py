exec(open('../k5b3w2/red5.py').read().split('N=130')[0])
from flint import nmod_mat
H6=lambda i,j:s(i+j+6); W=lambda i,j:1+nu(i+j+1)
# Lemma G2 recursions and zero set
for n in range(0,90):
    q,r=divmod(n,3); g2=bord(W2,n)
    if r==0: f=bord(W,q)*DS(W1,q)[0]**2
    elif r==1: f=DS(W,q+1)[0]*bord(W1,q)*DS(W1,q)[0]
    else: f=DS(W,q+1)[0]*bord(W1,q)*DS(W1,q+1)[0]
    assert g2==f or g2==-f,(n,g2,f)
    assert (g2!=0)==(inD(n) or inD(n+1) or inD(n+2)),n
print('G2 ok')
pr=2**61-1
for n in range(1,400):
    d=nmod_mat(n,n,[s(i+j+6) for i in range(n) for j in range(n)],pr).det()
    assert (int(d)!=0)==any(inD(e) for e in range(n-2,n+7)),n
print('k=6 theorem n<400 ok')
