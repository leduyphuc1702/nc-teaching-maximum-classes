"""Checks a class JSON (list of {"concept": [...], "teach": [...]}) against the definition of an NC-teacher of
order d (d = size of the first teaching set): concepts distinct, every teaching set has size d, no two concepts
agree on the union of their teaching sets. Also prints |C|/m^d and the Lagrangian lambda (Baum-Eagon, many
random starts) of the teaching sets, a lower bound on lim M(n,d)/n^d by the blow-up lemma.

  verify_d.py class.json m
"""
import itertools
import json
import random
import sys
from collections import Counter

W = json.load(open(sys.argv[1]))
m = int(sys.argv[2])
C = [(frozenset(w["concept"]), frozenset(w["teach"])) for w in W]
d = len(C[0][1])
assert len({A for A, _ in C}) == len(C), "repeated concept"
assert all(len(S) == d and max(S) < m for _, S in C), "bad teaching set"
for (A, SA), (B, SB) in itertools.combinations(C, 2):
    U = SA | SB
    assert A & U != B & U, ("clash", sorted(A), sorted(B), sorted(U))
print(f"{sys.argv[1]}: {len(C)} concepts over {m} points, NC-teacher of order {d}, no clashes; "
      f"|C|/m^d = {len(C) / m**d:.6f}")

w = Counter(tuple(sorted(S)) for _, S in C)


def L(x):
    tot = 0.0
    for S, c in w.items():
        p = c
        for i in S:
            p *= x[i]
        tot += p
    return tot


random.seed(0)
best = (0, None)
for _ in range(60):
    x = [random.random() + 0.05 for _ in range(m)]
    s = sum(x)
    x = [t / s for t in x]
    for _ in range(2000):
        g = [0.0] * m
        for S, c in w.items():
            for i in S:
                p = c
                for j in S:
                    if j != i:
                        p *= x[j]
                g[i] += p
        s = sum(x[i] * g[i] for i in range(m))
        x = [x[i] * g[i] / s for i in range(m)]
    if L(x) > best[0]:
        best = (L(x), x)
print(f"lambda ~ {best[0]:.6f} at x = {[round(t, 4) for t in best[1]]}")
