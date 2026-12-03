"""Write the D-7 (R2-2) fixture: LWI Vermilion `Geometry/Infiltration` region 0 (`Barren Land`)
as stored in the EnDMC 7.0.1 Mapper oracle, and the centre of cell 68803.

    python extract_ve_barren_land.py <oracle.g09.hdf> <out_dir>

Output `barren_land.parts.bin`: u32 part count, then per part a u32 point count and the points
as little-endian f64 x, y pairs (closed parts, as stored). `cell_68803.json`: the cell centre.
"""
import json
import struct
import sys
from pathlib import Path

import h5py

src, out = Path(sys.argv[1]), Path(sys.argv[2])
out.mkdir(parents=True, exist_ok=True)
with h5py.File(src, "r") as f:
    g = f["Geometry/Infiltration"]
    name = g["Attributes"][0]["Name"].decode()
    info = g["Polygon Info"][0]  # point start, point count, part start, part count
    parts = g["Polygon Parts"][int(info[2]):int(info[2]) + int(info[3])]
    pts = g["Polygon Points"][int(info[0]):int(info[0]) + int(info[1])]
    centre = f["Geometry/2D Flow Areas/VE_VermilionRi/Cells Center Coordinate"][68803].tolist()
assert name == "Barren Land", name
buf = bytearray(struct.pack("<I", len(parts)))
for s, n in parts:
    buf += struct.pack("<I", int(n))
    buf += pts[int(s):int(s) + int(n)].astype("<f8").tobytes()
(out / "barren_land.parts.bin").write_bytes(bytes(buf))
(out / "cell_68803.json").write_text(json.dumps({"source": str(src), "region": name, "parts": [int(n) for _, n in parts], "cell": 68803, "centre": centre}, indent=1))
print(name, [int(n) for _, n in parts], centre)
