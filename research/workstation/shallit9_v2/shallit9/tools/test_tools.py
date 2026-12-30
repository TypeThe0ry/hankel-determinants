"""Cross-checks: wall.py (Desnanot-Jacobi mod p) against direct determinants.

Run: python3 test_tools.py     (should print 'all tests passed')
"""
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from seq import prefix, term  # noqa: E402
from wall import wall_mod, det_mod  # noqa: E402
from exact_check import bareiss_det, hankel  # noqa: E402

a = prefix(400)
assert "".join(map(str, a[:16])) == "1223231423141232"
assert all(term(i) == a[i] for i in range(400))

for p in (2, 3, 5, 7, 1000003):
    H, _ = wall_mod(p, 12, 60, a)
    for n in range(0, 13):
        for k in range(0, 61):
            direct = 1 % p if n == 0 else det_mod(hankel(a, n, k), p)
            assert H[n][k] == direct, (p, n, k, H[n][k], direct)

for n in range(1, 10):
    for k in range(0, 40):
        ex = bareiss_det(hankel(a, n, k))
        assert ex % 1000003 == det_mod(hankel(a, n, k), 1000003)
print("all tests passed")

# p-adic valuation tool vs exact valuations
from padic import padic_wall, vp
for p in (2, 3, 5):
    V, _ = padic_wall(p, 16, 80, a=prefix(400))
    for n in range(1, 17):
        for k in range(0, 81):
            assert V[n][k] == vp(bareiss_det(hankel(a, n, k)), p), (p, n, k)
print("padic tests passed")
