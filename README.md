# NC-maximum classes: code and data

```
Code and data for "On the size of NC-maximum classes" (working draft, paper/nc_writeup.pdf;
shared with H. U. Simon for comments on 2026-12-05, author list provisional).
Le Duy Phuc, December 2026. Python 3 + numpy (+ python-sat for sym3/ and m72/); CaDiCaL and drat-trim for SAT runs.
All computations ran on one laptop (Apple M4, 10 cores, 16 GB).

Checkers / bounds
  verify_d.py class.json m   checks a class (list of {"concept","teach"}) against the definition of an NC-teacher
                             over m points and estimates its Lagrangian
  table.py                   the bound table (restriction, column, growth, products, gluing)
  glue.py                    builds and checks the glued classes in glue/ (M(8,3)>=162, ..., M(12,4)>=1403)
  lam3.py scan|build n       explicit order-3 class by iterated gluing; build 44 checks all pairs and certifies
                             Lagrangian >= 0.33352 > 1/3 with exact rationals (lam/lam3_n44.json: labels, x)
  blowup.py, growth_step.py  blow-ups and the one-step growth lemma
  hexagon_check.py           hexagon structure of the cube minus the Hamming code (n = 7, 15)

witness_n5_d2_K25.json, witness_n6_d2_K37.json, circ/circ_m7_d3_K112.json: M(5,2)=25, M(6,2)=37, M(7,3)=112
growth/, glue/, blowups/, lam/: blow-up, growth, product, glued and explicit order-3 classes

m15/  the case n = 15, d = 7
  gen_fast.py k / run_fast.sh / run_sub.sh   hexagon CNF for the cube minus H_15, invariant under the first k rows
                                             of the BCH [15,7,5] code (k = 0: no symmetry), CaDiCaL + drat-trim
  bch.py                                     the BCH-equivariant encoding (CEGAR and full modes)
  gen_perfect.py f / run_perfect.sh          same for other perfect codes: Vasil'ev codes (and, rand<seed>) and
                                             op<k> = k-th code of Ostergard-Pottonen (arXiv:0806.2513v3 source,
                                             file anc/perfect15, not included; put it in m15/op09/anc/)
  op09_invariants.py / .txt                  perfectness check, rank and kernel of all 5983 codes (669 = Hamming)
  results.txt, results_perfect.txt           all runs: every instance UNSAT with a verified DRAT proof
  local.py, verify15.py                      ball-local encoding (n = 7 sanity check: SAT, decoded teacher valid)

sym3/  translation-invariant search for M(8,3) >= 171 (sweep_n8_d3_K171.txt: dim 3: 65/77 UNSAT, 12 unknown;
       dim 2: 6/32 UNSAT, 26 unknown; nothing found)
m72/   cube-and-conquer setup for M(7,2) >= 51 (204 cubes; status.txt: 7 sampled cubes undecided at 10-60 min)
```
