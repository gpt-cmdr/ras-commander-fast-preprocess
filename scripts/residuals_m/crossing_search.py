"""Search crossing-formula variants that reproduce a native crossing exactly (workstream M).

Segments are given as shortest-roundtrip binary32 values (Rust `{:?}` output, exact).
"""
from __future__ import annotations

import itertools
import sys

import numpy as np

f32 = np.float32


def variants(P0, P1, Q0, Q1):
    out = {}
    for T in ("f32", "f64"):
        c = (lambda v: f32(v)) if T == "f32" else (lambda v: float(v))
        for (a0, a1, b0, b1, nm) in ((P0, P1, Q0, Q1, "PQ"), (Q0, Q1, P0, P1, "QP")):
            x0, y0, x1, y1 = c(a0[0]), c(a0[1]), c(a1[0]), c(a1[1])
            u0, v0, u1, v1 = c(b0[0]), c(b0[1]), c(b1[0]), c(b1[1])
            m1 = (y1 - y0) / (x1 - x0)
            m2 = (v1 - v0) / (u1 - u0)
            for anc1, anc2 in itertools.product((0, 1), (0, 1)):
                bb1 = (y0 - m1 * x0) if anc1 == 0 else (y1 - m1 * x1)
                bb2 = (v0 - m2 * u0) if anc2 == 0 else (v1 - m2 * u1)
                for order in (0, 1):
                    x = (bb2 - bb1) / (m1 - m2) if order == 0 else (bb1 - bb2) / (m2 - m1)
                    for ye in ("m1", "m2"):
                        y = (m1 * x + bb1) if ye == "m1" else (m2 * x + bb2)
                        out[f"si {T} {nm} anc{anc1}{anc2} ord{order} y{ye}"] = (f32(x), f32(y))
            # parametric
            n = x1 - x0; n2 = y1 - y0; n3 = u1 - u0; n4 = v1 - v0
            den = n4 * n - n3 * n2
            t1 = (n3 * (y0 - v0) - n4 * (x0 - u0)) / den
            out[f"par {T} {nm}"] = (f32(x0 + t1 * n), f32(y0 + t1 * n2))
            # station from elevation difference (linear root of d = mod - terr)
            for anc in (0, 1):
                xa = x0 if anc == 0 else x1
                ya = y0 if anc == 0 else y1
                vb = v0 + m2 * (xa - u0)
                d = ya - vb
                x = xa - d / (m1 - m2)
                out[f"root {T} {nm} anc{anc}"] = (f32(x), f32(y0 + m1 * (x - x0)))
    return out


def parse(s):
    a, b = s.split(",")
    return (f32(a), f32(b))


if __name__ == "__main__":
    P0, P1, Q0, Q1 = (parse(s) for s in sys.argv[1:5])
    tx, ty = f32(sys.argv[5]), f32(sys.argv[6])
    for k, (x, y) in variants(P0, P1, Q0, Q1).items():
        mark = "  <== x" if x == tx else ""
        mark += " y" if y == ty else ""
        print(f"{k:32s} {x!r:>14} {y!r:>14}{mark}")
