"""Run the cubes of cubes.json with CaDiCaL, P at a time, cap seconds each; with --proof also write a DRAT proof
and check it with drat-trim (proof deleted after checking). Appends "k case status seconds [drat]" to status.txt
and skips cubes already listed there.

  run.py P cap [--proof] [k1 k2 ...]
"""
import json
import os
import subprocess
import sys
import time
from concurrent.futures import ThreadPoolExecutor

P, cap = int(sys.argv[1]), int(sys.argv[2])
proof = "--proof" in sys.argv
only = [int(a) for a in sys.argv[3:] if a.isdigit()]
cubes = json.load(open("cubes.json"))
done = {int(l.split()[0]) for l in open("status.txt")} if os.path.exists("status.txt") else set()
todo = [k for k in (only or range(len(cubes))) if k not in done]


def cube_cnf(k):
    case, units = cubes[k]
    path = f"/tmp/m72_{k:03d}.cnf"
    with open(f"base_{case}.cnf") as src, open(path, "w") as out:
        head = src.readline().split()
        out.write(f"p cnf {head[2]} {int(head[3]) + len(units)}\n")
        for line in src:
            out.write(line)
        for u in units:
            out.write(f"{u} 0\n")
    return path


def run(k):
    f = cube_cnf(k)
    t = time.time()
    cmd = ["cadical", "-q", "-t", str(cap), f] + ([f[:-4] + ".drat", "--no-binary"] if proof else [])
    out = subprocess.run(cmd, capture_output=True, text=True).stdout
    st = "UNSAT" if "s UNSATISFIABLE" in out else "SAT" if "s SATISFIABLE" in out else "UNKNOWN"
    dt = int(time.time() - t)
    chk = ""
    if proof and st == "UNSAT":
        c = subprocess.run(["/tmp/drat-trim/drat-trim", f, f[:-4] + ".drat", "-t", "40000"],
                           capture_output=True, text=True).stdout
        chk = "VERIFIED" if "s VERIFIED" in c else "NOT-VERIFIED"
    if st == "SAT":
        open(f"sat_{k:03d}.txt", "w").write(out)
    for p in (f, f[:-4] + ".drat"):
        if os.path.exists(p):
            os.remove(p)
    line = f"{k} {cubes[k][0]} {st} {dt}s {chk}".strip()
    with open("status.txt", "a") as s:
        s.write(line + "\n")
    print(line, flush=True)


with ThreadPoolExecutor(P) as ex:
    list(ex.map(run, todo))
