"""Degenerate cases (1),(2) for k=11 at orders 3q+1: direct check of the claimed values."""
from fractions import Fraction as Fr
from common import *
for u in range(1, 30):
    x = Fr(5, 2)
    if inD(u-1) and not (inD(u) or inD(u+1)):
        q = 3*u
        lhs = P_mu(3, 4, 1, q, x); rhs = D(3, q) * h(4, q+1)
        print('deg1 u=%d q=%d n=%d' % (u, q, 3*q+1), lhs == rhs, rhs != 0,
              'G1_u', G(1, u), 'D3_{q+1}', D(3, q+1), 'S3', S(3, q+1), 'G3_q', G(3, q), 'T4_{q+1}', T(4, q+1))
    if inD(u+2) and not (inD(u) or inD(u+1) or inD(u-1)):
        q = 3*u + 2
        lhs = P_mu(3, 4, 1, q, x); rhs = C * D(3, q+1) * h(4, q)
        print('deg2 u=%d q=%d n=%d' % (u, q, 3*q+1), lhs == rhs, rhs != 0,
              'D3_q', D(3, q), 'S3_q', S(3, q), 'G3_q', G(3, q), 'T4_q', T(4, q))
