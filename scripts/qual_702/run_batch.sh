#!/usr/bin/env bash
# Workstream U batch: native 7.0.2 recomputes (serial, one HEC-RAS job at a time), comparisons,
# and Rust runs. Usage: run_batch.sh <case>:<repeats> ...   e.g. run_batch.sh safb:3 elc:2
PY=a local work folder
Q="$(dirname "$0")/qual702.py"
for spec in "$@"; do
  id=${spec%%:*}; n=${spec##*:}; [ "$n" = "$id" ] && n=1
  "$PY" "$Q" stage "$id"
  for k in $(seq 1 "$n"); do "$PY" "$Q" native "$id" "r$k"; done
  "$PY" "$Q" compare "$id"
  "$PY" "$Q" rust "$id" r1
done
echo BATCH-DONE
