"""Compare workstream K (rust-k) results with workstream J's (rust-j) per case and variant."""
import json
from pathlib import Path
import sys as _sys; from pathlib import Path as _P; _sys.path.insert(0, str(_P(__file__).resolve().parents[1]))
from data_roots import ORACLE_ROOT  # FAST_PREPROCESS_ORACLE_ROOT
M=ORACLE_ROOT
import sys; sys.path.insert(0,'.')
CASES=["be-g01","be-g02","be-g03","be-g06","be-g08","be-g09","be-g10","be-g11","be-g12","be-g13","be-g01-clcmfn","be-g09-clcmfn","muncie-g02","muncie-g04","chippewa-g01","weise-g08","davis-g02","ebfe-amite-wa2","ebfe-maurepas","ebfe-cummins10m"]
def strip(p):
    if isinstance(p,dict): return {k:strip(v) for k,v in p.items() if not any(t in k for t in ('second','wall','time','hash'))}
    if isinstance(p,list): return [strip(x) for x in p]
    return p
rows=[]
for c in CASES:
    k=json.loads((M/c/'rust-k.done.json').read_text()); j=json.loads((M/c/'rust-j.done.json').read_text())
    for name,v in k['variants'].items():
        jv=j['variants'].get(name)
        same = jv is not None and strip(v.get('parity'))==strip(jv.get('parity')) and (strip(v.get('bundle_compare'))==strip(jv.get('bundle_compare')))
        p=next(iter(v.get('parity',{}).values()),{})
        s=lambda d,*ks: (lambda x: x)(eval('d'+''.join(f'[{q!r}]' for q in ks))) if d else None
        try:
            tag=f"S1 {p['stage1']['bitwise_faces_all']}/{p['faces']} S2 {p['stage2_cell_n']['bitwise']}/{p['cells']} S3 {p['stage3']['faces_bitwise']}/{p['faces']} S4 {p['stage4']['volume_all']['bitwise_cells']}/{p['cells']}"
        except Exception as e: tag=f'rc={v.get("rc")} {v.get("error","")}'
        bc=v.get('bundle_compare')
        bn=f" bundle {sum(1 for x in bc.values() if isinstance(x,dict) and x.get('status')=='bitwise')}/{len(bc)}" if isinstance(bc,dict) else ''
        rows.append((c,name,same,tag+bn))
for r in rows: print(f'{r[0]:16s} {r[1]:22s} same_as_J={r[2]!s:5s} {r[3]}')
json.dump([dict(case=a,variant=b,same_as_j=c,summary=d) for a,b,c,d in rows],open(r'a local work folder','w'),indent=1)
