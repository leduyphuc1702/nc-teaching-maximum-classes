"""An explicit class of order 3 with Lagrangian above 1/3, by iterated gluing (Lemma glue) of blow-ups of the
37-class of order 2.

Points 0..n-1 carry block labels in {0..5} (blocks of the 37-class). For every point p, the level-p concepts are
  (concept of the blow-up of the 37-class on the points before p, restricted blocks) , 1 at p, 0 after p,
taught by (its order-2 teaching set) + {p}. Concepts of different levels p < q differ at q, which is in the
teaching set of the level-q concept; inside a level the blow-up lemma applies. The teaching-set polynomial is
  F(x) = sum_p x_p sum_{T(c)={i,j}} X_i(<p) X_j(<p),   X_i(<p) = weight of block-i points before p,
and its maximum over the simplex tends to lambda_2/3 = 61/177 > 1/3.

  lam3.py scan N1 N2      Baum-Eagon maximum of F for n = N1..N2
  lam3.py build n         builds the class for n, checks it from the definition, and certifies
                          lambda >= F(x) > 1/3 with exact rational arithmetic at a rounded x
"""
import json
import sys
from collections import Counter
from fractions import Fraction

import numpy as np

W = json.load(open("witness_n6_d2_K37.json"))
w = Counter(tuple(sorted(e["teach"])) for e in W)
Y = np.array([12, 12, 10, 9, 7, 9]) / 59


def labels(n):
    cnt, lab = np.zeros(6), []
    for k in range(n):
        i = int(np.argmax(Y * (k + 1) - cnt))
        lab.append(i)
        cnt[i] += 1
    return lab


def F_grad(x, lab):
    n = len(x)
    X = np.zeros(6)
    pre = np.zeros((n, 6))
    for p in range(n):
        pre[p] = X
        X[lab[p]] += x[p]
    Q = sum(c * pre[:, i] * pre[:, j] for (i, j), c in w.items())
    F = float(x @ Q)
    dQ = np.zeros((n, 6))
    for (i, j), c in w.items():
        dQ[:, i] += c * pre[:, j]
        dQ[:, j] += c * pre[:, i]
    # d/dx_q of sum_{p>q} x_p Q(pre_p) = sum_{p>q} x_p dQ_p[lab_q]
    S = np.cumsum((x[:, None] * dQ)[::-1], axis=0)[::-1]
    tail = np.vstack([S[1:], np.zeros(6)])
    g = Q + tail[np.arange(n), lab]
    return F, g


def maximise(n, it=4000):
    lab = labels(n)
    x = np.full(n, 1.0 / n)
    for _ in range(it):
        F, g = F_grad(x, lab)
        x = x * g / (3 * F)
    return F_grad(x, lab)[0], x, lab


if sys.argv[1] == "scan":
    for n in range(int(sys.argv[2]), int(sys.argv[3]) + 1):
        F, x, lab = maximise(n)
        print(n, f"{F:.6f}", "> 1/3" if F > 1 / 3 else "")
    sys.exit()

n = int(sys.argv[2])
F, x, lab = maximise(n, 20000)
blocks = [[q for q in range(n) if lab[q] == i] for i in range(6)]
C = []  # (concept mask, teach mask)
for p in range(n):
    before = [[q for q in B if q < p] for B in blocks]
    for e in W:
        i, j = sorted(e["teach"])
        val = {l: (l in e["concept"]) for l in range(6)}
        for a in before[i]:
            for b in before[j]:
                c = 0
                for l in range(6):
                    for pos, q in enumerate(before[l]):
                        if l in (i, j):
                            piv = a if l == i else b
                            ip = before[l].index(piv)
                            bit = (pos > ip) if not val[l] else not (pos > ip)  # tournament D[piv][val]
                            if q == piv:
                                bit = val[l]
                        else:
                            bit = val[l]
                        if bit:
                            c |= 1 << q
                c |= 1 << p
                C.append((c, (1 << a) | (1 << b) | (1 << p)))
cm = np.array([c for c, _ in C], dtype=np.uint64)
tm = np.array([t for _, t in C], dtype=np.uint64)
assert len(set(cm.tolist())) == len(C), "repeated concept"
assert all(bin(t).count("1") == 3 for t in tm.tolist())
for k in range(len(C)):
    U = tm[k] | tm[k + 1:]
    assert not np.any(((cm[k] ^ cm[k + 1:]) & U) == 0), ("clash", k)
xr = [Fraction(round(v * 10**6), 10**6) for v in x]
s = sum(xr)
xr = [v / s for v in xr]
val = sum(xr[a] * xr[b] * xr[c] for _, t in C
          for a, b, c in [[q for q in range(n) if t >> q & 1]])
print(f"n={n}: {len(C)} concepts, NC-teacher of order 3 checked (no clash among all pairs); "
      f"lambda >= {float(val):.6f} ({'> 1/3' if val > Fraction(1, 3) else 'NOT > 1/3'}, exact rational check)")
json.dump({"n": n, "labels": lab, "x": [str(v) for v in xr], "lambda_lower": str(val)},
          open(f"lam/lam3_n{n}.json", "w"))
