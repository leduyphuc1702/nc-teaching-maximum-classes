"""Streaming, vectorised version of bch.py's 'full' CNF: G = span of k BCH basis vectors (k = 0: no symmetry).
Clauses go to a body file unsorted; deduplicate with
  LC_ALL=C sort -u -S 2G body > body.u ; then prepend the header (wc -l).
Memory stays O(number of concepts * 15).

  gen_fast.py k seed out_body
"""
import random
import sys
import time

import numpy as np

n, d = 15, 7
k, seed, out = int(sys.argv[1]), int(sys.argv[2]), sys.argv[3]
a = [1]
for _ in range(14):
    x = a[-1] << 1
    a.append(x ^ 0b10011 if x & 16 else x)
dirof = {a[i]: i for i in range(n)}
allv = np.arange(1 << n)
syn = np.zeros(1 << n, dtype=np.int64)
syn3 = np.zeros(1 << n, dtype=np.int64)
for i in range(n):
    syn[allv >> i & 1 == 1] ^= a[i]
    syn3[allv >> i & 1 == 1] ^= a[3 * i % 15]
popcount = np.array([bin(x).count("1") for x in range(1 << n)])
bch = [int(v) for v in allv[(syn == 0) & (syn3 == 0)]]


def echelon(vs):
    basis = []
    for v in vs:
        for b in basis:
            v = min(v, v ^ b)
        if v:
            basis.append(v)
            basis.sort(reverse=True)
    return basis


def reduce(v, basis):
    for b in basis:
        v = min(v, v ^ b)
    return v


B7 = echelon(bch)
G = echelon(B7[:k] if seed == 0 else random.Random(seed).sample(B7, k))
assert len(G) == k
concepts = allv[syn != 0]
var, ref, gw = {}, {}, {}
lit = np.zeros((1 << n, n), dtype=np.int32)
for v in concepts:
    v = int(v)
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
        lit[v, i] = var[key] if (v ^ g, v ^ g ^ (1 << i)) in ref[key] else -var[key]
assert len(var) == 35840 >> k
reps = np.unique([reduce(int(v), G) for v in concepts])
print(f"k={k} seed={seed}: {len(var)} vars, {len(reps)} reps", flush=True)
bitsel = (1 << np.arange(n))
t0, rows = time.time(), 0
with open(out, "w") as f:
    for t, c in enumerate(reps):
        sel = (popcount[concepts ^ c] <= d + 1) & (concepts != c)
        if k == 0:
            sel &= concepts > c
        c2 = concepts[sel]
        D = ((c2 ^ c)[:, None] & bitsel) != 0
        M = np.concatenate([np.where(D, lit[c][None, :], 0), np.where(D, lit[c2], 0)], axis=1)
        taut = ((M[:, :, None] == -M[:, None, :]) & (M[:, :, None] != 0)).any(axis=(1, 2))
        M = np.sort(M[~taut], axis=1)
        f.write("".join(" ".join(str(x) for x in row if x) + " 0\n" for row in M.tolist()))
        rows += len(M)
        if t % 2000 == 0:
            print(f"  rep {t}/{len(reps)} rows {rows} {time.time() - t0:.0f}s", flush=True)
print(f"done: {rows} rows (before dedup), {time.time() - t0:.0f}s, vars {len(var)}", flush=True)
