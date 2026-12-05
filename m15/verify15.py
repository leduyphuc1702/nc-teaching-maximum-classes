"""Decodes a CaDiCaL model of full_k0_s0.cnf into a teacher for {0,1}^15 minus the Hamming code and checks it from
the definition: 30720 distinct concepts, |T(c)| = 7, no two concepts agree on T(c) u T(c'). The hexagon literal
map is recomputed here (same convention as gen_fast.py with k = 0); the clash check does not use it.

  verify15.py model.txt     -> writes teacher_n15.json if valid
"""
import json
import sys

import numpy as np

n = 15
a = [1]
for _ in range(14):
    x = a[-1] << 1
    a.append(x ^ 0b10011 if x & 16 else x)
dirof = {a[i]: i for i in range(n)}
allv = np.arange(1 << n)
syn = np.zeros(1 << n, dtype=np.int64)
for i in range(n):
    syn[allv >> i & 1 == 1] ^= a[i]
concepts = allv[syn != 0]
model = {int(x) for line in open(sys.argv[1]) if line.startswith("v") for x in line.split()[1:] if int(x) > 0}
var = {}
T = np.zeros(1 << n, dtype=np.int64)
for v in concepts:
    v = int(v)
    j = dirof[int(syn[v])]
    h = v ^ (1 << j)
    for i in range(n):
        if i == j:
            continue
        w = (1 << i) | (1 << j) | (1 << dirof[a[i] ^ a[j]])
        h0 = min(h, h ^ w)
        key = (h0, w)
        if key not in var:
            var[key] = len(var) + 1
        bits = sorted(b for b in range(n) if w >> b & 1)
        cyc = [h0 ^ sum(1 << b for b in S) for S in ([bits[0]], bits[:2], [bits[1]], bits[1:], [bits[2]],
                                                      [bits[0], bits[2]])]
        fwd = any(cyc[t] == v and cyc[(t + 1) % 6] == v ^ (1 << i) for t in range(6))
        if fwd == (var[key] in model):
            T[v] |= 1 << i
pc = np.array([bin(t).count("1") for t in range(1 << n)])
assert len(concepts) == 30720 and (pc[T[concepts]] == 7).all()
for c in concepts:
    D = concepts ^ c
    bad = (D != 0) & ((D & (T[c] | T[concepts])) == 0)
    assert not bad.any(), ("clash", int(c), int(concepts[bad][0]))
json.dump([{"concept": [i for i in range(n) if v >> i & 1], "teach": [i for i in range(n) if T[v] >> i & 1]}
           for v in map(int, concepts)], open("teacher_n15.json", "w"))
print("valid NC-teacher of order 7 for 30720 concepts over 15 points")
