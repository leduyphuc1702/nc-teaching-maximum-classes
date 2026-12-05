"""Checks the hexagon reduction for C = {0,1}^n minus the Hamming code (n = 7, 15).

n = 15: edge and hexagon counts, every concept-concept edge lies in exactly one hexagon (3-cube whose two
opposite corners are codewords), every 8-set of coordinates contains exactly 16 codewords.
n = 7: on the 112-class (circ/circ_m7_d3_K112.json) the orientation c -> c+e_i iff i in T(c) covers every
edge exactly once, never points at a codeword, makes every hexagon a directed 6-cycle, and every square face of
concepts has exactly one source; the per-syndrome count of distinct omitted sets and the translation bound.
"""
import itertools
import json
from collections import Counter, defaultdict


def code(n):
    syn = lambda w: [w >> i & 1 and i + 1 or 0 for i in range(n)]
    s = lambda w: __import__("functools").reduce(lambda a, b: a ^ b, syn(w), 0)
    return [w for w in range(1 << n) if s(w) == 0], s


def hexagons(n, H):
    Hs = set(H)
    w3 = [h for h in H if bin(h).count("1") == 3]
    hexes = set()
    for h in H:
        for w in w3:
            if h < h ^ w:
                hexes.add((h, w))
    owner = Counter()
    for h, w in hexes:
        bits = [i for i in range(n) if w >> i & 1]
        verts = [h ^ sum(1 << b for b in S) for k in (1, 2) for S in itertools.combinations(bits, k)]
        for v in verts:
            for b in bits:
                u = v ^ (1 << b)
                if u not in Hs and v < u:
                    owner[v, u] += 1
    return hexes, owner, Hs


# n = 15
n = 15
H, syn = code(n)
hexes, owner, Hs = hexagons(n, H)
concepts = (1 << n) - len(H)
edges = sum(1 for v in range(1 << n) if v not in Hs for i in range(n) if (v ^ (1 << i)) not in Hs and v < v ^ (1 << i))
print(f"n=15: |H|={len(H)}, concepts={concepts}, concept-concept edges={edges}, hexagons={len(hexes)}, "
      f"edges in hexagons={len(owner)}, max multiplicity={max(owner.values())}")
Hset = H
cnt = Counter(sum(1 for h in Hset if h & ~sum(1 << i for i in S) & ((1 << n) - 1) == 0)
              for S in itertools.combinations(range(n), 8))
print("n=15: codewords inside an 8-set:", dict(cnt))

# n = 7 on the 112-class
n = 7
W = json.load(open("circ/circ_m7_d3_K112.json"))
T = {sum(1 << i for i in w["concept"]): set(w["teach"]) for w in W}
H = [v for v in range(1 << n) if v not in T]
hexes, owner, Hs = hexagons(n, H)
Hl = set(H)
syn = lambda v: next(i for i in range(n) if v ^ (1 << i) in Hl)   # coset label = direction to the codeword
assert set(T) == {v for v in range(1 << n) if v not in Hs}
cover = Counter()
for v, t in T.items():
    for i in t:
        assert (v ^ (1 << i)) not in Hs, "teaching coordinate points at a codeword"
        cover[min(v, v ^ 1 << i), max(v, v ^ 1 << i)] += 1
print(f"n=7: edges={len(owner)}, each covered exactly once: {set(cover.values()) == {1} and len(cover) == len(owner)}")
out = lambda v, i: i in T[v]
cyc = 0
for h, w in hexes:
    bits = [i for i in range(n) if w >> i & 1]
    ok = True
    for k in (1, 2):
        for S in itertools.combinations(bits, k):
            v = h ^ sum(1 << b for b in S)
            o = sum(out(v, b) for b in bits if (v ^ (1 << b)) not in Hs)
            ok &= o == 1
    cyc += ok
print(f"n=7: hexagons={len(hexes)}, directed 6-cycles={cyc}")
src = Counter()
for v in T:
    for i, j in itertools.combinations(range(n), 2):
        q = [v, v ^ 1 << i, v ^ 1 << j, v ^ 1 << i ^ 1 << j]
        if v == min(q) and all(x in T for x in q):
            bi, bj = 1 << i, 1 << j
            s = sum(1 for x in q if out(x, i) and out(x, j))
            src[s] += 1
print("n=7: square faces of concepts by number of sources:", dict(src))
per = defaultdict(set)
for v, t in T.items():
    per[syn(v)].add(frozenset(range(n)) - frozenset(t))
print("n=7: distinct omitted sets per syndrome:", sorted(len(s) for s in per.values()), "(lower bound 2)")
