"""Hexagon CNF (no symmetry) for C = {0,1}^15 minus a perfect code P, for non-linear P (Vasil'ev codes):
P = {(u, u+v, parity(u) + f(v)) : u in F_2^7, v in H_7} with f: H_7 -> F_2. Checks that P is perfect, then
writes the clause body (one clause per pair of concepts at distance <= 8, tautologies dropped); dedup with sort -u.
Same orientation convention as gen_fast.py: a hexagon is the 3-cube between two codewords h, h' at distance 3,
keyed by (min(h, h'), h ^ h'); its reference cycle starts at min(h, h').

  gen_perfect.py fname out_body       fname in: lin (f = 0, linear), and, rand<seed>, op<k> (k-th code of [OP09])
"""
import random
import sys
import time

import numpy as np

n, d = 15, 7
fname, out = sys.argv[1], sys.argv[2]
h7 = [v for v in range(128) if not (lambda s: s)(
    __import__("functools").reduce(lambda x, y: x ^ y, [i + 1 for i in range(7) if v >> i & 1], 0))]
assert len(h7) == 16


def op09(k):
    """k-th code (0-based) of the Ostergard-Pottonen classification (arXiv:0806.2513v3 source, anc/perfect15):
    one code per line, 2048 hex words; bit 3 is unused."""
    with open("op09/anc/perfect15") as fh:
        for _ in range(k):
            fh.readline()
        words = [int(t, 16) for t in fh.readline().split()]
    keep = [b for b in range(16) if b != 3]
    return sorted(sum(((w >> b) & 1) << i for i, b in enumerate(keep)) for w in words)


if fname == "lin" or fname.startswith("op"):
    f = {v: 0 for v in h7}
elif fname == "and":
    f = {v: (v & 1) & (v >> 1 & 1) for v in h7}
else:
    rnd = random.Random(int(fname[4:]))
    f = {v: rnd.randint(0, 1) for v in h7}
if fname.startswith("op"):
    P = op09(int(fname[2:]))
else:
    P = sorted({u | ((u ^ v) << 7) | (((bin(u).count("1") + f[v]) & 1) << 14) for u in range(128) for v in h7})
assert len(P) == 2048
allv = np.arange(1 << n)
cw = np.full(1 << n, -2)       # -1: codeword; j >= 0: direction of the unique codeword neighbour
Pa = np.array(P)
cw[Pa] = -1
cnt = np.zeros(1 << n, dtype=np.int64)
for j in range(n):
    nb = Pa ^ (1 << j)
    cnt[nb] += 1
    cw[nb] = np.where(cw[nb] == -1, -1, j)
assert (cnt[cw != -1] == 1).all() and (cnt[Pa] == 0).all(), "not a perfect code"
linear = all((x ^ y) in set(P) for x in P[:40] for y in P[:40])
print(f"f={fname}: perfect code, linear={linear}", flush=True)

concepts = allv[cw >= 0]
var, ref = {}, {}
lit = np.zeros((1 << n, n), dtype=np.int32)
for v in concepts:
    v = int(v)
    j = int(cw[v])
    for i in range(n):
        if i == j:
            continue
        u = v ^ (1 << i)
        h, h2 = v ^ (1 << j), u ^ (1 << int(cw[u]))
        w = h ^ h2
        assert bin(w).count("1") == 3
        h0 = min(h, h2)
        key = (h0, w)
        if key not in var:
            var[key] = len(var) + 1
            bits = sorted(b for b in range(n) if w >> b & 1)
            cyc = [h0 ^ sum(1 << b for b in S) for S in ([bits[0]], bits[:2], [bits[1]], bits[1:], [bits[2]],
                                                          [bits[0], bits[2]])]
            ref[key] = {(cyc[t], cyc[(t + 1) % 6]) for t in range(6)}
        lit[v, i] = var[key] if (v, u) in ref[key] else -var[key]
assert len(var) == 35840, len(var)
popcount = np.array([bin(x).count("1") for x in range(1 << n)])
bitsel = (1 << np.arange(n))
t0, rows = time.time(), 0
with open(out, "w") as fo:
    for c in concepts:
        sel = (popcount[concepts ^ c] <= d + 1) & (concepts > c)
        c2 = concepts[sel]
        D = ((c2 ^ c)[:, None] & bitsel) != 0
        M = np.concatenate([np.where(D, lit[c][None, :], 0), np.where(D, lit[c2], 0)], axis=1)
        taut = ((M[:, :, None] == -M[:, None, :]) & (M[:, :, None] != 0)).any(axis=(1, 2))
        M = np.sort(M[~taut], axis=1)
        fo.write("".join(" ".join(str(x) for x in row if x) + " 0\n" for row in M.tolist()))
        rows += len(M)
print(f"done: {rows} rows, {time.time() - t0:.0f}s, vars {len(var)}", flush=True)
