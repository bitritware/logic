"""Derived operation NOZ(a,b) = sgn(a^2+b^2) of the paper (Section III). Run: python3 -I check_noz.py (stdlib only)."""
import itertools
D = (-1, 0, 1)
P = list(itertools.product(D, D))
sg = lambda x: (x > 0) - (x < 0)
SYN = lambda a, b: sg(a + b)
DIF = lambda a, b: sg(a - b)
OR  = lambda a, b: sg((a + b) ** 2)
XOR = lambda a, b: sg((a - b) ** 2)
NOZ = lambda a, b: sg(a * a + b * b)
PHI = lambda a, b: (SYN(a, b), DIF(a, b))
for a, b in P:
    assert (NOZ(a, b) == 0) == ((a, b) == (0, 0))
    assert PHI(OR(a, b), XOR(a, b)) == (NOZ(a, b), a * b)
    assert PHI(NOZ(a, b), a * b) == (OR(a, b), XOR(a, b))
    assert NOZ(a, b) == OR(OR(a, a), OR(b, b))
assert [p for p in P if NOZ(*p) != OR(*p)] == [(-1, 1), (1, -1)]
print('NOZ: ALL ASSERTIONS PASSED (9 points)')
