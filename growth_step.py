"""One-step growth M(n,d) >= M(n-1,d) + ceil(d M(n-1,d)/(n-1)): double the point that lies in the most
teaching sets (blow-up with blocks (2,1,...,1)), then check the new class directly against the definition
(independent of blowup.py's own check). Writes the class to growth/.

  growth_step.py class.json m
"""
import itertools
import json
import math
import os
import sys
from collections import Counter

import blowup

path, m = sys.argv[1], int(sys.argv[2])
W = json.load(open(path))
cls = [(set(w["concept"]), tuple(sorted(w["teach"]))) for w in W]
d = len(cls[0][1])
assert all(len(T) == d for _, T in cls)
deg = Counter(i for _, T in cls for i in T)
p, dp = max(deg.items(), key=lambda x: (x[1], -x[0]))
K = len(cls)
bound = K + math.ceil(d * K / m)
ks = [2 if i == p else 1 for i in range(m)]
out, n = blowup.blowup(cls, m, ks)
assert n == m + 1 and len(out) == K + dp

C = [(frozenset(b for b in range(n) if v >> b & 1), frozenset(b for b in range(n) if t >> b & 1)) for v, t in out]
assert len({A for A, _ in C}) == len(C), "repeated concept"
assert all(len(S) == d for _, S in C), "teaching set size"
for (A, SA), (B, SB) in itertools.combinations(C, 2):
    U = SA | SB
    assert A & U != B & U, "clash"

os.makedirs("growth", exist_ok=True)
outp = f"growth/grow_n{n}_d{d}_K{len(C)}.json"
json.dump([{"concept": sorted(A), "teach": sorted(S)} for A, S in C], open(outp, "w"))
print(f"{path}: |C|={K} on m={m}, d={d}, degrees {sorted(deg.values(), reverse=True)}; doubled point {p} "
      f"(in {dp} sets) -> {len(C)} concepts on n={n}, verified; formula bound {bound}; "
      f"upper n/(n-d)*K = {n * K / (n - d):.2f}; {outp}")
