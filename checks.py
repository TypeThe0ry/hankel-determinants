"""Small exact checks for the five drafts. Python 3, no dependencies."""
def det(s,n,k=0):
    a=[s[k+i:k+i+n] for i in range(n)]
    sign=prev=1
    for i in range(n-1):
        if not a[i][i]:
            j=next((j for j in range(i+1,n) if a[j][i]),None)
            if j is None: return 0
            a[i],a[j]=a[j],a[i]
            sign=-sign
        p=a[i][i]
        for j in range(i+1,n):
            for h in range(i+1,n):
                v=p*a[j][h]-a[j][i]*a[i][h]
                assert v%prev==0
                a[j][h]=v//prev
        prev=p
    return sign*a[-1][-1]
def digital(b,f,t=1):
    s=[0]
    for i in range(1,100):
        s.append(t*s[i//b]+f(i%b))
    return s
def run():
    for b in range(3,11):
        s=digital(b,int)
        for n in range(1,25):
            for k in range(21):
                zero=(n,k)==(1,0) or any(all(q//b+2<=x%q<=q-q//b-1 for x in (n,n+k)) for q in (b,b*b,b**3,b**4))
                assert (det(s,n,k)==0)==zero,(b,n,k)
    print('01: bases 3..10, orders 1..24, shifts 0..20')
    s=digital(4,lambda x:x==2)
    assert all(det(s,n) for n in range(3,41))
    print('02: base 4 digit 2, orders 3..40')
    roots={t for t in range(-8,9) if any(det(digital(2,int,t),n)==0 for n in range(2,21))}
    assert roots=={0,-1,2,-2},roots
    print('03: integer roots in [-8,8], orders 2..20',sorted(roots))
    w='1'
    while len(w)<100: w=''.join(['','12','23','14','32'][int(c)] for c in w)
    s=list(map(int,w))
    def fold(i):
        while i%2: i//=2
        return (-1)**(i//2)
    u=[fold(i+1)+fold(i+2) for i in range(51)]
    v=[]
    for i in range(50):
        e,o=[((126,841),(61,841)),((50,61),(62,50)),((126,137),(841,61)),((61,50),(26,137))][i%4]
        v.extend([e[bool(u[i])],o[bool(u[i+1])]])
    for label,seq in [('04',s),('05 B',v)]:
        assert all(det(seq,n,k) for n in range(1,25) for k in range(41))
        print(label,'orders 1..24, shifts 0..40')
if __name__=='__main__':
    if not __debug__: raise RuntimeError('Run without -O')
    run()
