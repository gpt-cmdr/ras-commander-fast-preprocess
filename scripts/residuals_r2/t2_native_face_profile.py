import json, sys
from ras_commander.terrain.RasTerrainMod import RasTerrainMod
W = r"a local work folder"
g = json.load(open(W + r"\t2_geom.json"))
xs = [p[0] for p in g["face"]]; ys = [p[1] for p in g["face"]]
out = {}
for tol in (0.01, 0.0):
    df = RasTerrainMod.get_terrain_profile(W + r"\t2\EC_ELouisianaCoastal.rasmap", W + r"\t2\EC_ELouisianaCoastal.g03.hdf", xs, ys, filter_tolerance=tol)
    pts = list(zip(df.station.tolist(), df.elevation.tolist()))
    out[str(tol)] = pts
    print(tol, len(pts), [p for p in pts if p[0] > 224])
json.dump(out, open(W + r"\t2_rc_profiles.json", "w"))
