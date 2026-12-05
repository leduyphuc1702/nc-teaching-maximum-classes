"""Rank and kernel dimension of every code of the Ostergard-Pottonen list (op09/anc/perfect15), with a perfectness
check; writes op09_invariants.txt "k rank kernel".  Hamming code: rank 11, kernel 11."""
import numpy as np

keep = [b for b in range(16) if b != 3]
out = open("op09_invariants.txt", "w")
for k, line in enumerate(open("op09/anc/perfect15")):
    w = np.array([int(t, 16) for t in line.split()])
    P = np.zeros_like(w)
    for i, b in enumerate(keep):
        P |= ((w >> b) & 1) << i
    cnt = np.zeros(1 << 15, int)
    for j in range(15):
        np.add.at(cnt, P ^ (1 << j), 1)
    cnt[P] += 1
    assert len(P) == 2048 and (cnt == 1).all(), k
    basis = []
    for v in (P ^ P[0]).tolist():
        for b in basis:
            v = min(v, v ^ b)
        if v:
            basis.append(v)
    mask = np.zeros(1 << 15, bool)
    mask[P] = True
    ker = sum(1 for c in (P ^ P[0]).tolist() if mask[P ^ c].all())
    out.write(f"{k} {len(basis)} {ker.bit_length() - 1}\n")
