"""Blow-up of an NC class of order 2.

Base: class C on [m] with teacher T, |T(c)| = 2. Replace coordinate i by a block B_i of k_i >= 0 points.
On a block B of size k use the tournament class of order 1 (Simon, ALT 2023, Thm 3.3): for every a in B
two complementary concepts D[a][0], D[a][1], both taught by {a}, with D[a][x](a) = x (transitive
tournament: D[a][0] = {points after a}, D[a][1] = its complement in B).
New class: for c in C with T(c) = {i,j} and a in B_i, b in B_j, the concept that is D[a][c(i)] on B_i,
D[b][c(j)] on B_j and the constant c(l) on every other block B_l; teaching set {a,b}.
Size: sum over c of k_i k_j.  This script builds the class and checks the no-clash property directly.

  blowup.py witness.json k_1 ... k_m
"""
import itertools
import json
import re
import sys


def load(path):
    w = json.load(open(path))
    mm = re.search(r"_[nm](\d+)_", path)
    m = int(mm.group(1))
    return [(set(e["concept"]), tuple(e["teach"])) for e in w], m


def blowup(cls, m, ks):
    start = [sum(ks[:l]) for l in range(m + 1)]
    n = start[m]
    out = []
    for c, T in cls:
        for choice in itertools.product(*[range(ks[i]) for i in T]):
            v = 0
            for l in range(m):
                if l not in T and l in c:
                    v |= ((1 << ks[l]) - 1) << start[l]
            t = 0
            for l, p in zip(T, choice):
                blk = ((1 << ks[l]) - 1) & ~((1 << (p + 1)) - 1)   # D[p][0] = points after p
                if l in c:
                    blk ^= (1 << ks[l]) - 1                       # D[p][1] = its complement
                v |= blk << start[l]
                t |= 1 << (start[l] + p)
            out.append((v, t))
    return out, n


def check(out):
    for x in range(len(out)):
        vx, tx = out[x]
        for y in range(x + 1, len(out)):
            vy, ty = out[y]
            if (vx ^ vy) & (tx | ty) == 0:
                return False, (x, y)
    return True, None


if __name__ == "__main__":
    cls, m = load(sys.argv[1])
    ks = [int(t) for t in sys.argv[2:]]
    assert len(ks) == m
    out, n = blowup(cls, m, ks)
    ok, bad = check(out)
    distinct = len({v for v, _ in out})
    print(f"base |C|={len(cls)} on m={m}, blocks {ks}: n={n}, |C'|={len(out)}, distinct={distinct}, "
          f"no-clash={ok}, |C'|/n^2={len(out) / n**2:.4f}, n(n-1)={n * (n - 1)}")
