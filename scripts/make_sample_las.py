"""Write a synthetic LAS 2.0 file (examples/data/synthetic_well.las) with a
shale / water sand / oil sand / shale sequence, for tests and notebooks.
The data are generated, not from a real well."""
from __future__ import annotations

import pathlib

import numpy as np

OUT = pathlib.Path(__file__).resolve().parents[1] / "examples" / "data" / "synthetic_well.las"


def make():
    rng = np.random.default_rng(7)
    depth = np.arange(8000.0, 8400.0, 0.5)
    gr = np.full_like(depth, 110.0)
    rt = np.full_like(depth, 2.5)
    rhob = np.full_like(depth, 2.50)
    nphi = np.full_like(depth, 0.33)
    sand_w = (depth >= 8120) & (depth < 8180)  # water sand, phi 0.24
    sand_o = (depth >= 8200) & (depth < 8290)  # oil sand, phi 0.22
    for mask, phi, r in ((sand_w, 0.24, 0.9), (sand_o, 0.22, 30.0)):
        gr[mask] = 30.0
        rhob[mask] = 2.65 - phi * 1.65
        nphi[mask] = phi + 0.02
        rt[mask] = r
    gr += rng.normal(0, 4, depth.size)
    rhob += rng.normal(0, 0.01, depth.size)
    rt *= np.exp(rng.normal(0, 0.05, depth.size))
    nphi += rng.normal(0, 0.008, depth.size)
    gr[:4] = -999.25  # a few null values at the top

    OUT.parent.mkdir(parents=True, exist_ok=True)
    with open(OUT, "w") as fh:
        fh.write("~Version Information\n VERS.   2.0 : CWLS LOG ASCII STANDARD - VERSION 2.0\n WRAP.   NO  : ONE LINE PER DEPTH STEP\n")
        fh.write("~Well Information\n STRT.FT  8000.0 : START DEPTH\n STOP.FT  8399.5 : STOP DEPTH\n STEP.FT  0.5 : STEP\n NULL.    -999.25 : NULL VALUE\n WELL.    SYNTHETIC-1 : WELL\n COMP.    PETROKIT EXAMPLE : COMPANY\n")
        fh.write("~Curve Information\n DEPT.FT : DEPTH\n GR  .GAPI : GAMMA RAY\n RT  .OHMM : DEEP RESISTIVITY\n RHOB.G/C3 : BULK DENSITY\n NPHI.V/V : NEUTRON POROSITY\n")
        fh.write("~ASCII\n")
        for row in zip(depth, gr, rt, rhob, nphi):
            fh.write(" ".join(f"{v:10.4f}" for v in row) + "\n")
    print("wrote", OUT)


if __name__ == "__main__":
    make()
