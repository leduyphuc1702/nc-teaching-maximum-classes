#!/bin/bash
# run_perfect.sh fname [count]  -> gen_perfect.py, sort -u, CaDiCaL (cap 3 h) + DRAT, drat-trim; results_perfect.txt
cd "$(dirname "$0")"
f=$1
../.venv/bin/python -u gen_perfect.py $f /tmp/pbody_$f | tail -2
LC_ALL=C sort -u -S 1G -T /tmp /tmp/pbody_$f > /tmp/pbody_$f.u && rm /tmp/pbody_$f
nc=$(wc -l < /tmp/pbody_$f.u | tr -d ' ')
if [ "$2" == count ]; then echo "f=$f: $nc clauses (count only)" | tee -a results_perfect.txt; rm /tmp/pbody_$f.u; exit; fi
{ echo "p cnf 35840 $nc"; cat /tmp/pbody_$f.u; } > perfect_$f.cnf && rm /tmp/pbody_$f.u
/usr/bin/time -l cadical -q -t 10800 perfect_$f.cnf /tmp/perfect_$f.drat > cadp_$f.out 2>&1
r=$(grep '^s ' cadp_$f.out); v=""
if [[ $r == *UNSATISFIABLE* ]]; then
  v=$(~/tools/drat-trim/drat-trim perfect_$f.cnf /tmp/perfect_$f.drat -t 40000 2>&1 | grep -a -o 's VERIFIED\|s NOT VERIFIED' | head -1)
fi
rm -f /tmp/perfect_$f.drat
echo "f=$f: 35840 vars $nc clauses: $r $(grep -E ' real' cadp_$f.out | awk '{print $1"s"}') rss $(grep 'maximum resident' cadp_$f.out | awk '{print int($1/1048576)"MB"}') drat: $v" | tee -a results_perfect.txt
