# usage: run.sh <bin> <tag> ; env passes through
PY=a local work folder
cd a local work folder
for c in p_cpend_t q_0_after q_200_after q_200_before q_1100_after; do $1 all "a local work folder" --out "a local work folder" > cp/$c-$2.json 2>cp/$c-$2.log; echo "== $c"; $PY a local work folder $c cp/$c-$2 2>&1 | grep -v ": 0 differ" | cut -c1-160; rm -rf cp/$c-$2; done
