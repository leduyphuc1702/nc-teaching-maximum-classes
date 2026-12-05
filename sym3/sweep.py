"""Runs sym.py for every translation group V of dimension 1..d on [n], up to coordinate permutation and GL(k,2):
a group is a multiset of n columns in F_2^k spanning F_2^k; equivalent multisets are listed once.

  sweep.py n d K R [k,k,...]   (dimensions to try, default 1..d)      -> appends sym.py lines to sweep_n{n}_d{d}_K{K}.txt (skips groups already there)
"""
import itertools
import subprocess
import sys

n, d, K, R = map(int, sys.argv[1:5])
ks = [int(a) for a in sys.argv[5].split(",")] if len(sys.argv) > 5 else range(1, d + 1)


def apply(M, v, k):
    return sum(((bin(M[j] & v).count("1")) & 1) << j for j in range(k))


def groups(k):
    mats = [M for M in itertools.product(range(1 << k), repeat=k)
            if len({apply(M, v, k) for v in range(1 << k)}) == 1 << k]
    seen, out = set(), []
    for cnt in itertools.combinations_with_replacement(range(1 << k), n):
        span = {0}
        for c in cnt:
            span |= {s ^ c for s in span}
        if len(span) != 1 << k or cnt in seen:
            continue
        seen.update(tuple(sorted(apply(M, c, k) for c in cnt)) for M in mats)
        out.append(cnt)
    return out


out = f"sweep_n{n}_d{d}_K{K}.txt"
try:
    done = open(out).read()
except FileNotFoundError:
    done = ""
for k in ks:
    for cols in groups(k):
        tag = "V" + "-".join(map(str, cols)) + ":"
        if tag in done:
            continue
        r = subprocess.run([sys.executable, "sym.py", str(n), str(d), str(K), str(R), *map(str, cols)],
                           capture_output=True, text=True)
        line = (r.stdout.strip() or r.stderr.strip().splitlines()[-1])
        print(line, flush=True)
        open(out, "a").write(line + "\n")
