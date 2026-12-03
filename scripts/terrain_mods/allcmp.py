"""ras-preprocess all --compare --out per case; summarize every stage and compare every bundle dataset with the oracle."""
import sys, json, subprocess, time, os
from pathlib import Path
sys.path.insert(0, r'a local work folder')
from validation_sweep import compare_bundle, parity_summary
B = os.environ.get('RAS_PREPROCESS_BIN', r'a local work folder')
extra = os.environ.get('ALL_ARGS', '').split()
out = {}
for case in sys.argv[1:]:
    d = Path('cases') / case
    g = next((d / 'src').glob('*.oracle.hdf'))
    bundle = d / 'bundle'
    if bundle.exists():
        import shutil; shutil.rmtree(bundle)
    rep = d / 'all-report.json'
    t0 = time.perf_counter()
    r = subprocess.run([B, 'all', str(g), '--compare', '--report', str(rep), '--out', str(bundle), '--threads', '8'] + extra, capture_output=True, text=True)
    wall = time.perf_counter() - t0
    rec = {'rc': r.returncode, 'wall_s': round(wall, 2)}
    if r.returncode != 0:
        rec['error'] = (r.stderr or r.stdout).strip().splitlines()[-1][:600]
    else:
        rep_j = json.loads(rep.read_text())
        rec['parity'] = parity_summary(rep_j)
        rec['bundle'] = compare_bundle(bundle, g)
    out[case] = rec
    print(case, json.dumps(rec)[:900])
Path('evidence').mkdir(exist_ok=True)
Path(f"evidence/allcmp-{os.environ.get('TAG','run')}.json").write_text(json.dumps(out, indent=1))
