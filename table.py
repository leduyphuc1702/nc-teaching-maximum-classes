"""Bounds on M(n,d) (max size of a class on n points with an NC-teacher of order d), combining:
  exact: M(n,d) = 2^n for n <= 2d (KSZ 2019: {0,1}^{2d} has order d); M(n,1) = 2n; M(5,2) = 25; M(6,2) = 37;
         M(7,3) = 112;  M(n,0) = 1.
  lower: glue     M(n,d) >= M(n-1,d) + M(n-1,d-1)  (Simon: B on x_n=0, C on x_n=1 with n added to T);
         product  M(a+b, d1+d2) >= M(a,d1) M(b,d2);
         growth   M(n,d) >= L + ceil(d L/(n-1)),  L = lower bound for M(n-1,d)   (n > d);
         witness  M(n,2) >= 50 for n=7 etc. come out of these.
  upper: restriction  M(n,d) <= M(m,d) binom(n,d)/binom(m,d)  (d <= m <= n);
         glue         M(n-1,d) <= M(n,d) - M(n-1,d-1)  and  M(n-1,d-1) <= M(n,d) - M(n-1,d);
         link         M(n,d) <= 2n/d * M(n-1,d-1)  (count concepts whose teaching set contains a point p
                      and have c(p) = x: restricted to the other n-1 points they are NC of order d-1).
Prints a table of [lower, upper] and T = M/binom(n,d) ranges.
"""
import math
import sys
from fractions import Fraction

N = int(sys.argv[1]) if len(sys.argv) > 1 else 12
D = int(sys.argv[2]) if len(sys.argv) > 2 else 5
exact = {(5, 2): 25, (6, 2): 37, (7, 3): 112}
# blow-ups of the 37- and 112-classes, each checked against the definition (growth/, blowups/)
seed = {(7, 2): 50, (8, 2): 65, (9, 2): 83, (10, 2): 103, (11, 2): 124, (12, 2): 148,
        (8, 3): 160, (9, 3): 224, (10, 3): 312, (11, 3): 416, (12, 3): 544}
lo, hi, why = {}, {}, {}
for n in range(0, N + 1):
    for d in range(0, D + 1):
        if d == 0:
            lo[n, d] = hi[n, d] = 1
        elif n <= 2 * d:
            lo[n, d] = hi[n, d] = 2 ** n
        elif d == 1:
            lo[n, d] = hi[n, d] = 2 * n
        elif (n, d) in exact:
            lo[n, d] = hi[n, d] = exact[n, d]
        else:
            lo[n, d], hi[n, d] = seed.get((n, d), 0), 2 ** n
            why[n, d] = "blow-up"
        if lo[n, d] == hi[n, d]:
            why[n, d] = "exact"

changed = True
while changed:
    changed = False
    for n in range(1, N + 1):
        for d in range(1, min(D, n) + 1):
            cand = []
            for a in range(1, n):
                for d1 in range(0, d + 1):
                    if d1 <= a and d - d1 <= n - a:
                        cand.append((lo[a, d1] * lo[n - a, d - d1], f"prod ({a},{d1})x({n - a},{d - d1})"))
            if n - 1 >= d:
                L = lo[n - 1, d]
                cand.append((L + -(-d * L // (n - 1)), "growth"))
                cand.append((lo[n - 1, d] + lo[n - 1, d - 1], "glue"))
            if not cand or lo[n, d] == hi[n, d]:
                continue
            v, w = max(cand)
            if v > lo[n, d]:
                lo[n, d], why[n, d] = v, w
                changed = True
            ub = [hi[m, d] * math.comb(n, d) // math.comb(m, d) for m in range(d, n)]
            ub.append(2 * n * hi[n - 1, d - 1] // d)
            if n + 1 <= N:
                ub.append(hi[n + 1, d] - lo[n, d - 1])
                if d + 1 <= D:
                    ub.append(hi[n + 1, d + 1] - lo[n, d])
            u = min(ub)
            if u < hi[n, d]:
                hi[n, d] = u
                changed = True

for d in range(2, D + 1):
    print(f"d={d}")
    for n in range(2 * d, N + 1):
        b = math.comb(n, d)
        e = "=" if lo[n, d] == hi[n, d] else " "
        print(f"  n={n:2d}  {lo[n, d]:6d} {e}..{hi[n, d]:6d}   T in [{lo[n, d] / b:.3f}, {hi[n, d] / b:.3f}]   ({why[n, d]})")
