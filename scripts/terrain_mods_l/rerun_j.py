"""Rerun the workstream J Rust step (tag `l`) on the 20 validated cases with the workstream L binary.
Evidence goes to terrainmods2/evidence/validation-l/ instead of the repository."""
import os, sys
from pathlib import Path
os.environ.setdefault("VALIDATION_RUST_TAG", "l")
os.environ.setdefault("RAS_PREPROCESS_BIN", r"a local work folder")
sys.path.insert(0, r"a local work folder")
import validation_sweep as vs
vs.EVIDENCE = Path(r"a local work folder")
vs.EVIDENCE.mkdir(parents=True, exist_ok=True)
CASES = ["be-g01", "be-g02", "be-g03", "be-g06", "be-g08", "be-g09", "be-g10", "be-g11", "be-g12", "be-g13",
         "be-g01-clcmfn", "be-g09-clcmfn", "muncie-g02", "muncie-g04", "chippewa-g01", "weise-g08", "davis-g02",
         "ebfe-amite-wa2", "ebfe-maurepas", "ebfe-cummins10m"]
for c in (sys.argv[1:] or CASES):
    vs.run_case(c, ["rust"], {"rust"})
print("DONE")
