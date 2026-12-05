#!/bin/bash
# run_sub.sh "k seed" ...  -> full CNF for the subgroup, CaDiCaL (30 min cap) with DRAT, drat-trim on UNSAT
cd "$(dirname "$0")"
for ks in "$@"; do
  set -- $ks
  f=k$1_s$2
  ../.venv/bin/python -u bch.py $1 $2 full 2>&1 | tail -1
  /usr/bin/time -p cadical -q -t 1800 full_$f.cnf full_$f.drat > cad_$f.out 2>&1
  r=$(grep '^s ' cad_$f.out)
  v=""
  if [[ $r == *UNSATISFIABLE* ]]; then
    v=$(~/tools/drat-trim/drat-trim full_$f.cnf full_$f.drat 2>&1 | grep -a -o 's VERIFIED\|s NOT VERIFIED' | head -1)
    rm -f full_$f.drat
  fi
  echo "k=$1 seed=$2: $r $(grep real cad_$f.out) drat: $v" | tee -a results.txt
done
