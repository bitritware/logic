"""Checks of the statements added in chai_ismvl2027_v1: NOZ and its chain, the half and full adder,
the half-adder branches and words, and the split of the 127 subsets. Run: python3 -I check_additions.py (stdlib only)."""
import itertools
D = (-1, 0, 1)
P = list(itertools.product(D, D))
sg = lambda x: (x > 0) - (x < 0)
fold = lambda x: sg(x * x)
SYN = lambda a, b: sg(a + b)
DIF = lambda a, b: sg(a - b)
OR  = lambda a, b: fold(a + b)
XOR = lambda a, b: fold(a - b)
AND = lambda a, b: a * b
NOT = lambda a: sg(1 - a)
ANT = lambda a: -a
NOZ = lambda a, b: sg(a * a + b * b)
PHI = lambda a, b: (SYN(a, b), DIF(a, b))

# Section III: sum companion and the chain Phi, fold, Phi
for a, b in P:
    assert (NOZ(a, b) == 0) == ((a, b) == (0, 0))
    assert PHI(*(fold(x) for x in PHI(a, b))) == (NOZ(a, b), a * b)
    assert PHI(NOZ(a, b), a * b) == (OR(a, b), XOR(a, b))
assert [p for p in P if NOZ(*p) != OR(*p)] == [(-1, 1), (1, -1)]
assert all(NOZ(a, b) == SYN(OR(a, b), XOR(a, b)) for a in range(-20, 21) for b in range(-20, 21))

# Section III: the two implications
impK = lambda a, b: SYN(DIF(b, a), OR(a, b))
impL = lambda a, b: SYN(NOT(a), SYN(b, AND(a, b)))
assert all(impK(a, b) == max(-a, b) and impL(a, b) == min(1, 1 - a + b) for a, b in P)
assert [p for p in P if impK(*p) != impL(*p)] == [(0, 0)]

# Section V: balanced half adder, full adder
C = lambda a, b: SYN(a, DIF(b, SYN(a, b)))
S = lambda a, b: AND(SYN(a, b), DIF(XOR(a, b), AND(a, b)))
assert all(a + b == 3 * C(a, b) + S(a, b) for a, b in P)
for a, b, c in itertools.product(D, D, D):
    s1, c1 = S(a, b), C(a, b)
    s2, c2 = S(s1, c), C(s1, c)
    assert c1 + c2 in D and a + b + c == 3 * SYN(c1, c2) + s2

# Section V: 3 and 5 operator nodes are minimal over the seven primitives
table = lambda F: tuple(F(a, b) for a, b in P)
level = [{tuple(a for a, b in P), tuple(b for a, b in P)}]
seen, size = set(level[0]), {}
goal = {'C': table(C), 'S': table(S)}
for n in range(1, 6):
    new = {tuple(map(u, x)) for u in (NOT, ANT) for x in level[n - 1]}
    for i in range(n):
        new |= {tuple(map(g, x, y)) for g in (SYN, DIF, OR, XOR, AND) for x in level[i] for y in level[n - 1 - i]}
    new -= seen
    level.append(new)
    seen |= new
    size.update({k: n for k, v in goal.items() if v in new})
assert size == {'C': 3, 'S': 5}

# Section VI: branches and T9ID words of the half adder
branch = lambda F, a: tuple(F(a, b) for b in D)
assert [branch(S, a) for a in D] == [(1, -1, 0), (-1, 0, 1), (0, 1, -1)]
assert [branch(C, a) for a in D] == [(-1, 0, 0), (0, 0, 0), (0, 0, 1)]
assert tuple(u - v for u, v in zip((0, 0, 1), (1, 0, 0))) == (-1, 0, 1)
word = lambda F: '_'.join(''.join(str({0: 0, 1: 1, -1: 2}[F(a, b)]) for b in D) for a in D)
assert (word(S), word(C)) == ('120_201_012', '200_000_001')

# Theorem 6: 127 = 40 + 63 + 16 + 8
count = [0, 0, 0, 0]
ops = ['SYN', 'DIF', 'OR', 'XOR', 'AND', 'NOT', 'ANT']
for r in range(1, 8):
    for Q in map(set, itertools.combinations(ops, r)):
        if 'NOT' not in Q:
            count[1] += 1
        elif 'DIF' in Q or {'SYN', 'ANT'} <= Q:
            count[0] += 1
        elif 'ANT' not in Q:
            count[2] += 1
        else:
            count[3] += 1
assert count == [40, 63, 16, 8]
print('Additions of v1.4: ALL ASSERTIONS PASSED')
