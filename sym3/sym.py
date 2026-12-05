"""Translation-invariant NC classes: does a class of size >= K on [n] with an NC-teacher of order d exist that is
invariant under translation by a subspace V of F_2^n, with T(c + v) = T(c)?

Invariance forces V to be injective on every teaching set (c and c+v share T and must differ on it), so
dim V <= d; the class is a union of cosets of V, one teaching set per coset. Variables y[o,S] (coset o, S a
d-set with V injective on S); at most one S per coset; (o,S), (o',S') clash iff some concept of o and some of o'
agree on S u S'; |C| = |V| sum y >= K; restriction |C_X| <= R for every (n-1)-set X if R given.
V is given by the columns of its generator matrix: column i = integer whose bits are coordinate i of the gens.

  sym.py n d K R col_1 ... col_n      -> prints SAT/UNSAT and writes the class to found_*.json if SAT
"""
import functools
import itertools
import json
import operator
import os
import sys

from pysat.card import CardEnc, EncType
from pysat.formula import IDPool
from pysat.solvers import Cadical153

n, d, K, R = map(int, sys.argv[1:5])
cols = [int(a) for a in sys.argv[5:5 + n]]
k = max(cols).bit_length()
gens = [sum(((cols[i] >> j) & 1) << i for i in range(n)) for j in range(k)]
xs = lambda vs: functools.reduce(operator.xor, vs, 0)
V = sorted({xs(g for g, b in zip(gens, bits) if b) for bits in itertools.product((0, 1), repeat=k)})
assert len(V) == 1 << k, "columns must span F_2^k"
rank = lambda vs: len({xs(v for v, b in zip(vs, bits) if b) for bits in itertools.product((0, 1), repeat=len(vs))})
sets = [S for S in itertools.combinations(range(n), d) if rank([cols[i] for i in S]) == 1 << k]
reps, seen = [], set()
for c in range(1 << n):
    if c not in seen:
        reps.append(c)
        seen.update(c ^ v for v in V)
pool = IDPool()
y = {(o, S): pool.id((o, S)) for o in range(len(reps)) for S in sets}
cl = []
for o in range(len(reps)):
    cl += CardEnc.atmost([y[o, S] for S in sets], 1, vpool=pool, encoding=EncType.pairwise).clauses
mask = {S: sum(1 << i for i in S) for S in sets}
items = list(y.items())
for a in range(len(items)):
    (o, S), va = items[a]
    for b in range(a + 1, len(items)):
        (o2, S2), vb = items[b]
        if o2 == o:
            continue
        m = mask[S] | mask[S2]
        x = reps[o] ^ reps[o2]
        if any((x ^ v) & m == 0 for v in V):
            cl.append([-va, -vb])
need = -(-K // len(V))
if need > len(reps):
    sys.exit(print(f"K={K} needs {need} > {len(reps)} cosets"))
cl += CardEnc.atleast(list(y.values()), need, vpool=pool, encoding=EncType.seqcounter).clauses
if R:
    lim = R // len(V)
    for X in itertools.combinations(range(n), n - 1):
        lits = [v for (o, S), v in y.items() if set(S) <= set(X)]
        cl += CardEnc.atmost(lits, lim, vpool=pool, encoding=EncType.seqcounter).clauses
with Cadical153(bootstrap_with=cl) as s:
    budget = int(os.environ.get("SYM_BUDGET", "0"))
    if budget:
        s.conf_budget(budget)
    ok = s.solve_limited() if budget else s.solve()
    tag = f"n{n}_d{d}_K{K}_V{'-'.join(map(str, cols))}"
    if ok is None:
        sys.exit(print(f"{tag}: dimV={k} UNKNOWN after {budget} conflicts", flush=True))
    if ok:
        mod = set(l for l in s.get_model() if l > 0)
        cls = [{"concept": [i for i in range(n) if (reps[o] ^ v) >> i & 1], "teach": list(S)}
               for (o, S), var in y.items() if var in mod for v in V]
        json.dump(cls, open(f"found_{tag}.json", "w"))
    print(f"{tag}: dimV={k} cosets={len(reps)} sets={len(sets)} vars={len(y)} clauses={len(cl)} "
          f"-> {'SAT ' + str(len(cls)) if ok else 'UNSAT'}", flush=True)
