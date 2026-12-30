from flint import fmpz_mat, fmpq_mat
b=4
s=lambda m: (m%b)+s(m//b) if m else 0
def inD(n):
    if n<0: return False
    while n:
        if n%b not in (0,b-1): return False
        n//=b
    return True
det=lambda k,n: int(fmpz_mat(n,n,[s(i+j+k) for i in range(n) for j in range(n)]).det()) if n else 1
cnt=0
for n in range(1,230):
    d=det(5,n)
    assert (d==0)==(not any(inD(e) for e in range(n-2,n+6))),n
    if n>=2 and any(inD(e) for e in range(n,n+4)):
        same=(d>0)==(det(1,n+2)>0)
        assert same==(n%4==0 or n%16 in (2,10,13,15)),n
    cnt+=1
# chihat bound: -chibar_{n'+1} > 7/4 a^2 > gamma
print('b=4 theorem + sign rule ok for n<230',cnt)
