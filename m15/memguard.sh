#!/bin/bash
# kills cadical/drat-trim if system-wide free memory falls below 10%; exits when no solver has run for 60 checks
idle=0
while [ $idle -lt 600 ]; do
  if pgrep -x cadical >/dev/null || pgrep -x drat-trim >/dev/null; then
    idle=0
    f=$(memory_pressure -Q | awk -F': ' '/free percentage/ {gsub("%","",$2); print $2}')
    if [ -n "$f" ] && [ "$f" -lt 10 ]; then
      pkill -x cadical; pkill -x drat-trim; echo "$(date) killed solver at free=$f%" >> memguard.log
    fi
  else
    idle=$((idle+1))
  fi
  sleep 2  # wait-ok
done
