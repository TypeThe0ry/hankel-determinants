# Symbolic check (general weights) of the run formula for 2 <= n <= 5.
# The cases n = 2, 3, 4 are the base of the induction in Proposition 2.1.
from sympy import symbols, Matrix, Rational, cancel
from closed import levels
w = symbols('w0:6')
def s(n): return sum(w[j] for j in range(6) if (n >> j) & 1)
for n in range(2, 6):
    H = Matrix(n, n, lambda i, j: s(i + j)).det(method='berkowitz')
    G = Matrix(n, n, lambda i, j: (s(i + j + 1) - s(i + j)) if j < n - 1 else 1).det(method='berkowitz')
    g = 1; R = 0
    for k, r, typ, E, c in levels(n):
        u = (w[k + r] - 2**r * w[k]) / Rational(2)**(r - 1)
        g *= Rational(c.numerator, c.denominator) * u**E
        R += w[k]**2 / u
    ok_g = cancel(G - g) == 0
    ok_h = cancel(H - (-1)**n * g * R) == 0
    print(n, 'G-tilde formula:', ok_g, ' H formula:', ok_h)
    assert ok_g and ok_h
print('ALL OK')
