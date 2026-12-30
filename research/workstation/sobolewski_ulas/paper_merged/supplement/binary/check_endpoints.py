# The rectangle used by the box programs contains [x0,2] x [0,pi]:  1.30901699437494 < x0 = (3+sqrt 5)/4  and  3.1416 > pi.
from mpmath import iv, mp
iv.dps = 30
a = iv.mpf(mp.mpf('1.30901699437494')) < (3 + iv.sqrt(5)) / 4
b = iv.mpf(mp.mpf('3.1416')) > iv.pi
print('1.30901699437494 < x0 :', a, '   3.1416 > pi :', b)
assert a and b
