"""Simon's gluing M(n,d) >= M(n-1,d) + M(n-1,d-1): the order-d class B on x_n = 0, the order-(d-1) class C on
x_n = 1 with the new point added to every teaching set. Builds the classes that improve the bound table and checks
each against the definition (distinct concepts, teaching sets of size d, no clash).

  glue.py            writes glue/glue_n{n}_d{d}_K{K}.json
"""
import itertools
import json
import os

os.chdir(os.path.dirname(os.path.abspath(__file__)))
os.makedirs("glue", exist_ok=True)


def load(p):
    return [(frozenset(w["concept"]), frozenset(w["teach"])) for w in json.load(open(p))]


def check(C, n, d):
    assert len({A for A, _ in C}) == len(C), "repeated concept"
    assert all(len(S) == d and max(S) < n for _, S in C), "bad teaching set"
    for (A, SA), (B, SB) in itertools.combinations(C, 2):
        U = SA | SB
        assert A & U != B & U, ("clash", sorted(A), sorted(B), sorted(U))


def glue(B, C, n):
    p = n - 1
    return B + [(A | {p}, S | {p}) for A, S in C]


steps = [  # (n, d, B file or previous result, C file or previous result)
    (8, 3, "circ/circ_m7_d3_K112.json", "growth/grow_n7_d2_K50.json"),
    (9, 3, (8, 3), "growth/grow_n8_d2_K65.json"),
    (10, 4, "growth/prod_112x4_n9_d4_K448.json", (9, 3)),
    (11, 4, (10, 4), "growth/grow_n10_d3_K312.json"),
    (12, 4, (11, 4), "growth/blow_112_n11_d3_K416.json"),
]
done = {}
for n, d, b, c in steps:
    B = done[b] if isinstance(b, tuple) else load(b)
    C = done[c] if isinstance(c, tuple) else load(c)
    check(B, n - 1, d)
    check(C, n - 1, d - 1)
    G = glue(B, C, n)
    check(G, n, d)
    done[n, d] = G
    out = f"glue/glue_n{n}_d{d}_K{len(G)}.json"
    json.dump([{"concept": sorted(A), "teach": sorted(S)} for A, S in G], open(out, "w"))
    print(f"M({n},{d}) >= {len(B)} + {len(C)} = {len(G)}: checked, {out}")
