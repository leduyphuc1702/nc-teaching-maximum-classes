#!/bin/bash
# run_fast.sh "k seed" ... -> gen_fast.py, sort -u, CaDiCaL (cap 3 h) with DRAT, drat-trim; appends to results.txt
cd "$(dirname "$0")"
for ks in "$@"; do
  set -- $ks
  f=k$1_s$2
  ../.venv/bin/python -u gen_fast.py $1 $2 /tmp/body_$f | tail -1
  nv=$((35840 >> $1))
  LC_ALL=C sort -u -S 1G -T /tmp /tmp/body_$f > /tmp/body_$f.u && rm /tmp/body_$f
  nc=$(wc -l < /tmp/body_$f.u | tr -d ' ')
  { echo "p cnf $nv $nc"; cat /tmp/body_$f.u; } > full_$f.cnf && rm /tmp/body_$f.u
  /usr/bin/time -l cadical -q -t 10800 full_$f.cnf /tmp/full_$f.drat > cad_$f.out 2>&1
  r=$(grep '^s ' cad_$f.out)
  v=""
  if [[ $r == *UNSATISFIABLE* ]]; then
    v=$(~/tools/drat-trim/drat-trim full_$f.cnf /tmp/full_$f.drat -t 40000 2>&1 | grep -a -o 's VERIFIED\|s NOT VERIFIED' | head -1)
  fi
  rm -f /tmp/full_$f.drat
  echo "k=$1 seed=$2: $nv vars $nc clauses: $r $(grep -E ' real' cad_$f.out | awk '{print $1"s"}') rss $(grep 'maximum resident' cad_$f.out | awk '{print int($1/1048576)"MB"}') drat: $v" | tee -a results.txt
done
