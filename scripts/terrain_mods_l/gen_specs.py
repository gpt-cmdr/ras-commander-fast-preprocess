"""Generate the workstream L controlled specs: one feature per fully meshed 500 ft block of
Muncie g02, so every form crosses faces and no two features interact (except where a case
says so).

    python gen_specs.py <out_dir>
"""
import json
import sys
from pathlib import Path

# Lower-left corners of fully meshed 500 ft blocks of Muncie g02 (from the base oracle).
X0, Y0 = 404980.6574222861, 1801018.993304866


def block(i, j):
    return X0 + 500 * i + 250.0, Y0 + 500 * j + 250.0


B = {
    1: block(1, 4), 2: block(1, 5), 3: block(2, 3), 4: block(2, 4), 5: block(2, 5), 6: block(2, 6),
    7: block(3, 2), 8: block(3, 3), 9: block(3, 4), 10: block(3, 5), 11: block(3, 6), 12: block(4, 1),
    13: block(4, 2), 14: block(4, 3), 15: block(4, 4), 16: block(4, 5), 17: block(4, 6), 18: block(5, 1),
    19: block(5, 2), 20: block(5, 3), 21: block(5, 4), 22: block(5, 5), 23: block(9, 1), 24: block(10, 1),
    25: block(11, 1), 26: block(11, 2), 27: block(12, 1), 28: block(12, 2), 29: block(13, 1),
    30: block(10, 2),
}


def at(b, pts):
    cx, cy = B[b]
    return [[round(cx + x, 3), round(cy + y, 3)] for x, y in pts]


def rel(dz):
    return {"rel": dz}


def layers():
    L = []
    L.append({"name": "PolyA", "type": "Polygon", "priority": 4, "features": [
        {"ring": at(1, [(-120.3, -118.7), (121.1, -120.2), (119.4, -20.6), (-19.8, -21.3), (-21.2, 119.9), (-118.9, 121.4)]),
         "value": rel(-1.0), "et": "SetValue"},
        {"ring": at(2, [(-130.2, -100.4), (140.7, -80.1), (10.3, 130.6)]), "value": rel(0.5), "et": "SetIfHigher"},
        {"ring": at(3, [(-110.5, -60.2), (-20.1, -125.3), (115.6, -70.7), (90.2, 95.4), (-70.8, 110.1)]),
         "value": rel(-0.5), "et": "SetIfLower"},
        {"ring": at(4, [(-100.0, 0.3), (-50.2, -95.5), (60.4, -90.1), (105.6, 5.2), (55.3, 92.4), (-48.7, 97.6)]),
         "value": 2.0, "et": "Add"},
        {"ring": at(5, [(-120.0, -40.0), (30.0, -130.0), (90.0, -20.0), (-60.0, 70.0)]), "value": rel(-2.0), "et": "SetValue"},
        {"ring": at(5, [(-40.0, -60.0), (120.0, 10.0), (60.0, 130.0), (-90.0, 60.0)]), "value": rel(1.5), "et": "SetValue"},
    ]})
    L.append({"name": "PolyCP", "type": "Polygon", "priority": 3,
              "control_points": [
                  # B7: interior mass points
                  *[[*at(7, [(x, y)])[0], rel(dz)] for (x, y, dz) in [(-30.2, 10.4, -3.0), (40.6, -20.3, -1.0), (5.5, 60.7, 1.0)]],
                  # B8: perimeter points (within 20 ft of the perimeter, outside)
                  *[[*at(8, [(x, y)])[0], rel(dz)] for (x, y, dz) in [(-122.0, -100.0, -1.5), (125.0, -98.0, -0.5), (118.0, 104.0, 0.5), (-99.0, 126.0, 1.0)]],
              ],
              "features": [
                  {"ring": at(7, [(-110.2, -105.4), (108.9, -99.1), (115.3, 102.7), (-104.6, 110.8)]), "value": rel(0.0),
                   "et": "SetValue", "tol": 20.0},
                  {"ring": at(8, [(-115.1, -101.2), (117.4, -104.6), (113.2, 108.3), (-108.7, 115.9)]), "value": rel(0.0),
                   "et": "SetValue", "gen": 1, "tol": 20.0},
                  {"ring": at(9, [(-90.4, -110.3), (100.7, -95.6), (110.2, 90.5), (-95.1, 105.4)]), "value": rel(0.0),
                   "et": "SetIfLower", "gen": 1, "tol": 20.0,
                   "profile": [[0.0, rel(-1.0)], [180.0, rel(-2.0)], [400.0, rel(-0.5)], [600.0, rel(-1.5)], [790.0, rel(-1.0)]]},
                  {"ring": at(10, [(-100.3, -100.6), (99.8, -90.2), (105.1, 100.9), (-95.6, 98.3)]), "value": rel(0.0),
                   "et": "SetValue", "gen": 1, "tol": 20.0},
              ]})
    L.append({"name": "Ell", "type": "Circle", "priority": 2, "features": [
        {"x": B[11][0] + 3.3, "y": B[11][1] - 2.1, "rx": 90.0, "ry": 90.0, "angle": 0.0, "value": rel(-1.0), "et": "SetValue"},
        {"x": B[12][0] - 1.7, "y": B[12][1] + 4.2, "rx": 140.0, "ry": 70.0, "angle": 0.0, "value": rel(-0.5), "et": "SetIfLower"},
        {"x": B[13][0] + 2.2, "y": B[13][1] + 1.1, "rx": 150.0, "ry": 60.0, "angle": 30.0, "value": rel(0.5), "et": "SetIfHigher"},
        {"x": B[14][0] - 0.9, "y": B[14][1] - 3.4, "rx": 130.0, "ry": 75.0, "angle": -63.5, "value": rel(0.0), "et": "SetValue"},
        {"x": B[15][0] + 0.4, "y": B[15][1] + 0.6, "rx": 85.0, "ry": 85.0, "angle": 0.0, "value": 1.5, "et": "Add"},
    ]})
    L.append({"name": "Chan", "type": "Levee", "subtype": "Channel", "priority": 1, "features": [
        {"points": at(16, [(-180.2, -150.1), (-40.5, -20.3), (60.7, -10.9), (170.3, 140.6)]),
         "profile": [[0.0, rel(0.0)], [200.0, rel(-0.5)], [480.0, rel(-1.0)]], "top": 10, "ls": 2, "rs": 3, "reach": 60,
         "et": "SetIfLower"},
        {"points": at(17, [(-190.0, 0.0), (-140.0, 40.0), (-80.0, 50.0), (-20.0, 20.0), (40.0, -30.0), (100.0, -40.0),
                           (150.0, -10.0), (190.0, 30.0)]),
         "profile": [[0.0, rel(-0.5)], [300.0, rel(-1.5)], [500.0, rel(-3.0)], [700.0, rel(-4.0)]],
         "top": 8, "ls": 2, "rs": 2, "reach": 40, "et": "SetIfLower"},
        {"points": at(18, [(-170.4, 120.2), (10.6, 30.1), (160.2, -150.3)]), "profile": [], "top": 12, "ls": 2, "rs": 2,
         "reach": 50, "et": "SetIfLower"},
        {"points": at(19, [(-160.0, -160.0), (150.0, 140.0)]), "profile": [[0.0, rel(-0.5)], [440.0, rel(-1.0)]],
         "top": 30, "ls": 2, "rs": 2, "reach": 25, "et": "SetIfLower"},
        # Crosses the PadOver pad (B26): the channel (Priority 1) is applied after the pad (Priority 9).
        {"points": at(26, [(-200.0, -30.0), (200.0, 40.0)]), "profile": [[0.0, rel(-3.0)], [410.0, rel(-3.5)]],
         "top": 10, "ls": 2, "rs": 2, "reach": 50, "et": "SetIfLower"},
    ]})
    L.append({"name": "Lev", "type": "Levee", "subtype": "Levee", "priority": 0, "features": [
        {"points": at(20, [(-170.0, -120.0), (-10.0, 60.0), (170.0, -30.0)]),
         "profile": [[0.0, rel(1.5)], [450.0, rel(2.0)]], "top": 12, "ls": 3, "rs": 2, "reach": 50, "et": "SetIfHigher"},
        {"points": at(21, [(-150.0, -100.0), (130.0, 0.0), (-150.0, 60.0)]),
         "profile": [[0.0, rel(1.0)], [600.0, rel(1.0)]], "top": 8, "ls": 2, "rs": 2, "reach": 40, "et": "SetIfHigher"},
    ]})
    L.append({"name": "ChanSV", "type": "Levee", "subtype": "Channel", "priority": 5, "features": [
        {"points": at(22, [(-150.2, -40.3), (0.5, 10.4), (150.6, -20.2)]), "profile": [[0.0, rel(-2.0)], [310.0, rel(-2.5)]],
         "top": 6, "ls": 1, "rs": 1, "reach": 20, "et": "SetValue"},
    ]})
    L.append({"name": "LevCP", "type": "Levee", "subtype": "Levee", "priority": 6,
              "control_points": [[*at(23, [(x, y)])[0], rel(dz)] for (x, y, dz) in
                                 [(-100.0, -48.0, 1.0), (0.0, 3.0, 2.5), (60.0, 33.0, 2.0), (190.0, 95.0, 1.5)]],
              "features": [
                  {"points": at(23, [(-200.0, -100.0), (0.0, 0.0), (200.0, 100.0)]), "profile": [[0.0, rel(1.0)], [447.0, rel(1.2)]],
                   "top": 10, "ls": 2, "rs": 2, "reach": 40, "et": "SetIfHigher", "tol": 10.0},
              ]})
    L.append({"name": "LevAdd", "type": "Levee", "subtype": "Levee", "priority": 7, "features": [
        {"points": at(24, [(-160.0, 100.0), (0.0, -20.0), (170.0, 90.0)]), "profile": [[0.0, 1.5], [420.0, 2.5]],
         "top": 10, "ls": 2, "rs": 2, "reach": 50, "et": "Add"},
    ]})
    L.append({"name": "Sys", "type": "Levee", "subtype": "Channel", "priority": 8, "features": [
        {"points": at(25, [(-200.0, -100.0), (-50.0, -20.0), (0.0, 0.0)]), "profile": [[0.0, rel(-1.0)], [224.0, rel(-1.5)]],
         "top": 10, "ls": 2, "rs": 2, "reach": 40, "et": "SetIfLower", "system": "Ditch"},
        {"points": at(25, [(5.0, 2.0), (100.0, 80.0), (190.0, 120.0)]), "profile": [[0.0, rel(-1.5)], [220.0, rel(-2.0)]],
         "top": 8, "ls": 2, "rs": 2, "reach": 30, "et": "SetIfLower", "system": "Ditch"},
        {"points": at(27, [(-180.0, 50.0), (170.0, -60.0)]), "profile": [[0.0, rel(-1.0)], [370.0, rel(-1.0)]],
         "top": 10, "ls": 2, "rs": 2, "reach": 40, "et": "SetIfLower", "system": "Lone"},
    ]})
    L.append({"name": "PadOver", "type": "Polygon", "priority": 9, "features": [
        {"ring": at(26, [(-130.0, -110.0), (125.0, -100.0), (120.0, 115.0), (-125.0, 120.0)]), "value": rel(0.5), "et": "SetValue"},
    ]})
    return L


if __name__ == "__main__":
    out = Path(sys.argv[1])
    out.mkdir(parents=True, exist_ok=True)
    for base, name in [("muncie", "l1"), ("muncie-t0", "l1t")]:
        spec = {"base": base, "geom": "Muncie.g02", "terrain": "Terrain/Terrain.hdf", "layers": layers()}
        (out / f"{name}.json").write_text(json.dumps(spec, indent=1))
        print(out / f"{name}.json")
