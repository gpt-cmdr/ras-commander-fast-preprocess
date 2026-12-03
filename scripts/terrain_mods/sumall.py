import json, sys
d=json.load(open(sys.argv[1]))
for c,r in d.items():
    if r['rc']: print(f'{c:18s} REFUSED: {r["error"][:230]}'); continue
    for area,p in r['parity'].items():
        s1=p['stage1']; s3=p['stage3']; s4=p['stage4']
        b=r['bundle']
        bn = (sum(1 for v in b.values() if isinstance(v,dict) and v.get('status')=='bitwise'), len(b)) if isinstance(b,dict) else b
        print(f"{c:18s} S1 {s1['bitwise_faces']}/{s1['faces']} FP {s1['facepoints_elevation_bitwise']}/{s1['facepoints_elevation_total']} S2 {p['stage2_cell_n']['bitwise']}/{p['stage2_cell_n']['values']} S3 {s3['faces_bitwise']}/{s3['faces']} S4 {s4['volume_all']['bitwise_cells']}/{s4['volume_all']['cells']} minel {s4['minimum_elevation_all']['bitwise']} bundle {bn} wall {r['wall_s']}")
