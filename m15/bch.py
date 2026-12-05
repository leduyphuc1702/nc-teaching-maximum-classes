"""Is C = {0,1}^15 minus the Hamming code NC of order 7 with a teacher invariant under translation by a subgroup G of
the cyclic [15,7,5] BCH code?  Independent re-implementation of the hexagon reduction:

At the restriction bound every concept-concept edge {v, v+e_i} is covered by exactly one endpoint (i in T(v) or
i in T(v+e_i)), the direction toward the codeword neighbour is never in T(v), and clash-freeness forces every
hexagon (3-cube h + <a,b,c> with h, h+e_a+e_b+e_c codewords) to be a directed 6-cycle. So T is given by one bit
per hexagon; with G-invariance, one bit per G-orbit of hexagons. Clash clauses are added lazily (CEGAR): solve,
find all clashing pairs of the induced teacher, add their clauses, repeat. UNSAT of the final CNF refutes the
G-invariant construction; it is written to cnf_k{k}.cnf for an external DRAT check.

  bch.py k [seed]      k = dim G (0..7); G = span of k vectors of the BCH basis (seed 0: the first k)
"""
import itertools
import random
import sys
import time

import numpy as np
from pysat.solvers import Cadical153

n, d = 15, 7
k = int(sys.argv[1])
seed = int(sys.argv[2]) if len(sys.argv) > 2 else 0
a = [1]
for _ in range(14):
    x = a[-1] << 1
    a.append(x ^ 0b10011 if x & 16 else x)
s1 = lambda v: np.bitwise_xor.reduce([a[i] for i in range(n) if v >> i & 1] or [0])
s3 = lambda v: np.bitwise_xor.reduce([a[3 * i % 15] for i in range(n) if v >> i & 1] or [0])
syn = np.zeros(1 << n, dtype=np.int64)
for i in range(n):
    syn[np.arange(1 << n) >> i & 1 == 1] ^= a[i]
dirof = {a[i]: i for i in range(n)}
H = [v for v in range(1 << n) if syn[v] == 0]
bch = [v for v in H if s3(v) == 0]
assert len(H) == 2048 and len(bch) == 128 and min(bin(v).count("1") for v in bch if v) == 5


def echelon(vs):
    basis = []
    for v in vs:
        for b in basis:
            v = min(v, v ^ b)
        if v:
            basis.append(v)
            basis.sort(reverse=True)
    return basis


B7 = echelon(bch)
gens = B7[:k] if seed == 0 else random.Random(seed).sample(B7, k)
G = echelon(gens)
assert len(G) == k


def reduce(v, basis):
    for b in basis:
        v = min(v, v ^ b)
    return v


concepts = np.array([v for v in range(1 << n) if syn[v] != 0])
w3 = [w for w in H if bin(w).count("1") == 3]
var, ref, gw = {}, {}, {}
lit = np.zeros((1 << n, n), dtype=np.int64)  # lit[v,i]: literal of "i in T(v)", 0 = false
for v in concepts:
    j = dirof[int(syn[v])]
    h = v ^ (1 << j)
    for i in range(n):
        if i == j:
            continue
        m = dirof[a[i] ^ a[j]]
        w = (1 << i) | (1 << j) | (1 << m)
        Gw = gw.setdefault(w, echelon(G + [w]))
        h0 = reduce(h, Gw)
        key = (h0, w)
        if key not in var:
            var[key] = len(var) + 1
            bits = sorted(b for b in range(n) if w >> b & 1)
            cyc = [h0 ^ sum(1 << b for b in S) for S in ([bits[0]], bits[:2], [bits[1]], bits[1:], [bits[2]],
                                                          [bits[0], bits[2]])]
            ref[key] = {(cyc[t], cyc[(t + 1) % 6]) for t in range(6)}
        g = h ^ h0 if reduce(h ^ h0, G) == 0 else h ^ w ^ h0
        assert reduce(g, G) == 0
        lit[v, i] = var[key] if (v ^ g, v ^ g ^ (1 << i)) in ref[key] else -var[key]
print(f"k={k} |G|={1 << k} hexagon orbits={len(var)} (35840/|G| = {35840 >> k})", flush=True)
assert len(var) == 35840 >> k

orbit_rep = np.array([reduce(int(v), G) for v in concepts])
reps = np.unique(orbit_rep)
popcount = np.array([bin(x).count("1") for x in range(1 << n)])

if "full" in sys.argv:
    full, t0 = set(), time.time()
    for c in reps:
        c = int(c)
        for c2 in concepts[(popcount[concepts ^ c] <= d + 1) & (concepts != c)]:
            c2 = int(c2)
            Dm = c ^ c2
            cl = {int(l) for i in range(n) if Dm >> i & 1 for l in (lit[c, i], lit[c2, i]) if l}
            if not any(-l in cl for l in cl):
                full.add(tuple(sorted(cl)))
    assert () not in full
    with open(f"full_k{k}_s{seed}.cnf", "w") as f:
        f.write(f"p cnf {len(var)} {len(full)}\n")
        f.writelines(" ".join(map(str, cl)) + " 0\n" for cl in sorted(full, key=len))
    from collections import Counter
    print(f"full CNF: {len(var)} vars, {len(full)} clauses, lengths {sorted(Counter(map(len, full)).items())}, "
          f"{time.time() - t0:.0f}s", flush=True)
    sys.exit(0)
clauses, seen = [], set()
s = Cadical153()
t0, it = time.time(), 0
while True:
    it += 1
    ok = s.solve()
    if not ok:
        break
    model = set(l for l in s.get_model() if l > 0)
    val = np.vectorize(lambda l: (l > 0 and l in model) or (l < 0 and -l not in model), otypes=[bool])
    Tbits = (val(lit[concepts]) * (1 << np.arange(n))).sum(axis=1)
    Tm = np.zeros(1 << n, dtype=np.int64)
    Tm[concepts] = Tbits
    assert all(popcount[t] == d for t in Tbits)
    new = 0
    for c in reps:
        D = concepts ^ c
        bad = concepts[(D != 0) & ((D & (Tm[c] | Tm[concepts])) == 0)]
        for c2 in bad:
            key = (min(c, c2), max(c, c2))
            if key in seen:
                continue
            seen.add(key)
            Dm = c ^ c2
            cl = sorted({int(l) for i in range(n) if Dm >> i & 1 for l in (lit[c, i], lit[c2, i]) if l})
            if any(-l in cl for l in cl):
                continue
            s.add_clause(cl)
            clauses.append(cl)
            new += 1
    print(f"  iter {it}: SAT model with clashes, added {new} clauses (total {len(clauses)}) "
          f"{time.time() - t0:.0f}s", flush=True)
    if new == 0:
        print(f"k={k}: FOUND a G-invariant NC-teacher of order 7 for 30720 concepts", flush=True)
        np.save(f"teacher_k{k}_s{seed}.npy", Tm)
        sys.exit(0)
with open(f"cnf_k{k}_s{seed}.cnf", "w") as f:
    f.write(f"p cnf {len(var)} {len(clauses)}\n")
    f.writelines(" ".join(map(str, cl)) + " 0\n" for cl in clauses)
print(f"k={k} seed={seed}: UNSAT after {it} iterations, {len(clauses)} clauses, {time.time() - t0:.0f}s", flush=True)
