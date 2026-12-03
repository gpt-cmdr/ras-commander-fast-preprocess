#!/bin/bash
# usage: s4.sh case...  -> Stage 4 parity per case (native face minima from the oracle)
B=a local work folder
export RAS_PREPROCESS_EXPERIMENTAL_MODS=1
for c in "$@"; do
  g=$(ls cases/$c/src/*.oracle.hdf | head -1)
  $B stage4 "$g" --out cases/$c/s4.hdf --compare --report cases/$c/s4.json >/dev/null 2>cases/$c/s4.err || { echo "$c FAILED: $(tail -2 cases/$c/s4.err)"; continue; }
  a local work folder -c "
import json,sys; r=json.load(open('cases/$c/s4.json'))
for a in r['areas']:
  p=a['parity']; print('$c', a['area'], 'S4 volume', p['volume_all']['bitwise_cells'],'/',p['volume_all']['cells'], 'ulp',p['volume_all']['max_ulp'], 'first', p['volume_all']['first_mismatch'], '| minelev', p['minimum_elevation_all']['bitwise'], 'first', p['minimum_elevation_all']['first_mismatch'])"
done
