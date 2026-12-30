from defs import *
J=1<<16; A=A_arr(J)
l=np.arange(J//2-1)
print("A_{2l+1}=(-1)^l mod 3:", bool(((A[1::2][:len(l)]-(-1)**l)%3==0).all()))
print("A_{2l}=4(-1)^l mod 11:", bool(((A[0::2][:len(l)]-4*(-1)**l)%11==0).all()))
print("values",sorted(set(A.tolist())))
