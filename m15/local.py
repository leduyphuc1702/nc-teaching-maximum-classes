"""No symmetry assumed: is there an orientation of the hexagons (one bit each, Proposition 'hexagon reduction') such
that no two concepts inside the Hamming ball B(x0, r) clash? The clauses are a subset of those for the whole class
{0,1}^15 minus the Hamming code, so UNSAT here means that class has no NC-teacher of order 7, i.e. the cube minus the
Hamming code does not attain M(15,7) <= 30720.

  local.py r [x0]      -> writes local_r{r}_x{x0}.cnf (DIMACS) and prints its size
"""
import sys
import time
from collections import Counter

import numpy as np

import os
mdeg = int(os.environ.get("M", "4"))
n, d = (1 << mdeg) - 1, (1 << (mdeg - 1)) - 1
poly = {3: 0b1011, 4: 0b10011}[mdeg]
r = int(sys.argv[1])
x0 = int(sys.argv[2]) if len(sys.argv) > 2 else 0
a = [1]
for _ in range(n - 1):
    x = a[-1] << 1
    a.append(x ^ poly if x >> mdeg & 1 else x)
dirof = {a[i]: i for i in range(n)}
syn = np.zeros(1 << n, dtype=np.int64)
for i in range(n):
    syn[np.arange(1 << n) >> i & 1 == 1] ^= a[i]
popcount = np.array([bin(x).count("1") for x in range(1 << n)])
allv = np.arange(1 << n)
ball = allv[(syn != 0) & (popcount[allv ^ x0] <= r)]

var, ref = {}, {}


def literal(v, i):
    """literal of 'i in T(v)'; 0 if i is the codeword direction of v (never in T(v))"""
    j = dirof[int(syn[v])]
    if i == j:
        return 0
    m = dirof[a[i] ^ a[j]]
    w = (1 << i) | (1 << j) | (1 << m)
    h = v ^ (1 << j)
    h0 = min(h, h ^ w)
    key = (h0, w)
    if key not in var:
        var[key] = len(var) + 1
        bits = sorted(b for b in range(n) if w >> b & 1)
        cyc = [h0 ^ sum(1 << b for b in S) for S in ([bits[0]], bits[:2], [bits[1]], bits[1:], [bits[2]],
                                                      [bits[0], bits[2]])]
        ref[key] = {(cyc[t], cyc[(t + 1) % 6]) for t in range(6)}
    return var[key] if (v, v ^ (1 << i)) in ref[key] else -var[key]


t0 = time.time()
lit = {int(v): [literal(int(v), i) for i in range(n)] for v in ball}
cls = set()
for c in ball:
    c = int(c)
    others = ball[(ball > c) & (popcount[ball ^ c] <= d + 1)]
    for c2 in others:
        c2 = int(c2)
        Dm = c ^ c2
        cl = {l for i in range(n) if Dm >> i & 1 for l in (lit[c][i], lit[c2][i]) if l}
        if not any(-l in cl for l in cl):
            cls.add(tuple(sorted(cl)))
assert () not in cls
out = f"local_n{n}_r{r}_x{x0}.cnf"
with open(out, "w") as f:
    f.write(f"p cnf {len(var)} {len(cls)}\n")
    f.writelines(" ".join(map(str, cl)) + " 0\n" for cl in sorted(cls, key=len))
print(f"r={r} x0={x0}: {len(ball)} concepts, {len(var)} hexagon vars, {len(cls)} clauses, "
      f"lengths {sorted(Counter(map(len, cls)).items())}, {time.time() - t0:.0f}s -> {out}", flush=True)
