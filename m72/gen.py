"""M(7,2) >= 51 ?  Cube-and-conquer instance (extends cubes_n.py).

Base CNF (mnc.build(7,2)) + |C| >= K + restriction constraints |C_X| <= M(|X|,2) for |X| = 6, 5, 4 (37, 25, 16),
where C_X = concepts whose teaching set lies in X (Lemma 1: C_X restricted to X is NC of order 2).
Normal form as in cubes_n.py: S* = {0,1} maximises m(S) = #concepts taught by S, a concept taught by S* is
translated to 0. Case A: m(S*) = 4. Case B3: all m(S) <= 3 and m(S*) = 3. Cubes fix the concepts taught by {0,1},
reduced modulo translation, swap 0<->1 and permutations of 2..6.

  gen.py K   -> base_A.cnf, base_B3.cnf, cubes.json  [[case, [unit literals]], ...]
"""
import itertools
import json
import sys

from pysat.card import CardEnc, EncType
from pysat.formula import CNF

sys.path.insert(0, "..")
from mnc import build  # noqa: E402

n, d, K = 7, 2, int(sys.argv[1])
r = n - 2
PATS = [(0, 0), (1, 0), (0, 1), (1, 1)]
PERMS = list(itertools.permutations(range(r)))
LIMIT = {6: 37, 5: 25, 4: 16}


def concept(p, t):
    return p[0] | p[1] << 1 | t << 2


def canon(cfg):
    best = None
    for q in cfg:
        tr = {(p[0] ^ q[0], p[1] ^ q[1]): t ^ cfg[q] for p, t in cfg.items()}
        for sw in (False, True):
            s = {((p[1], p[0]) if sw else p): t for p, t in tr.items()}
            for perm in PERMS:
                pt = {p: sum(((t >> i) & 1) << perm[i] for i in range(r)) for p, t in s.items()}
                key = tuple(sorted(pt.items()))
                if best is None or key < best:
                    best = key
    return best


pool, sets, x, used, hard = build(n, d)
base = CNF(from_clauses=hard)
enc = lambda lits, b, kind: getattr(CardEnc, kind)(lits=lits, bound=b, vpool=pool, encoding=EncType.seqcounter).clauses
base.extend(enc(list(used.values()), K, "atleast"))
for m, lim in LIMIT.items():
    for X in itertools.combinations(range(n), m):
        lits = [x[c, S] for c in range(1 << n) for S in sets if set(S) <= set(X)]
        base.extend(enc(lits, lim, "atmost"))
cubes = []
for case in ("A", "B3"):
    f = CNF(from_clauses=base.clauses)
    if case == "B3":
        for S in sets:
            f.extend(enc([x[c, S] for c in range(1 << n)], 3, "atmost"))
    f.to_file(f"base_{case}.cnf")
    size = 3 if case == "A" else 2
    reps = set()
    for ps in itertools.combinations(PATS[1:], size):
        for ts in itertools.product(range(1 << r), repeat=size):
            reps.add(canon({(0, 0): 0, **dict(zip(ps, ts))}))
    for rep in sorted(reps):
        cubes.append([case, [x[concept(p, t), (0, 1)] for p, t in rep]])
    print(case, len(reps), "cubes, vars", pool.top, "clauses", len(f.clauses), flush=True)
json.dump(cubes, open("cubes.json", "w"))
