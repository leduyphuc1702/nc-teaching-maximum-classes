#!/bin/bash
# run_op09.sh k1 k2 ...  -> run_perfect.sh op<k> for each code of the [OP09] list not yet in results_perfect.txt
cd "$(dirname "$0")"
for k in "$@"; do
  grep -q "^f=op$k:" results_perfect.txt 2>/dev/null && continue
  bash run_perfect.sh op$k
  rm -f perfect_op$k.cnf cadp_op$k.out
done
