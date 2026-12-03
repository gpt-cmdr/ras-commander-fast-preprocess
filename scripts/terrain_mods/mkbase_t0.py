import sys, shutil, h5py
from pathlib import Path
from ras_commander import init_ras_project, GeomStorage
from ras_commander.geom.GeomPreprocessor import GeomPreprocessor
p = Path(sys.argv[1]); tol = float(sys.argv[2])
ras = init_ras_project(p, "7.0.1")
g = p / "Muncie.g02"
GeomStorage.set_2d_flow_area_settings(g, "2D Interior Area", face_profile_tol=tol, create_backup=False)
res = GeomPreprocessor.run_geometry_preprocessor("03", ras_object=ras, max_wait=900)
print("preprocess", bool(res), getattr(res, "error", None))
with h5py.File(p / "Muncie.g02.hdf", "r") as f:
    print(f["Geometry/2D Flow Areas/Attributes"][()])
