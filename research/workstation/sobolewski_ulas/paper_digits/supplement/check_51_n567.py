# Exact integer determinant of H_n for (b,a)=(5,1) and n=566,567 (det H_566 != 0, det H_567 = 0).
import flint
b,a=5,1
def c(m):
    t=0
    while m: t+=(m%b==a); m//=b
    return t
for n in (566,567):
    d=flint.fmpz_mat([[c(i+j) for j in range(n)] for i in range(n)]).det()
    print(n,'det H_n == 0' if d==0 else 'det H_n != 0 (%d digits)'%len(str(abs(d))),flush=True)
