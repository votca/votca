#!/usr/bin/env python3
#
# Copyright 2009-2026 The VOTCA Development Team (http://www.votca.org)
#
# Licensed under the Apache License, Version 2.0 (the "License");
# you may not use this file except in compliance with the License.
# You may obtain a copy of the License at
#
#     http://www.apache.org/licenses/LICENSE-2.0
#
# Unless required by applicable law or agreed to in writing, software
# distributed under the License is distributed on an "AS IS" BASIS,
# WITHOUT WARRANTIES OR CONDITIONS OF ANY KIND, either express or implied.
# See the License for the specific language governing permissions and
# limitations under the License.
#
"""Check UKS QSGW (water cation): the stored QSGW orbitals and energies, and
that a BSE-only rerun from the orb file reproduces the excitons."""

import argparse
import sys

import h5py
import numpy as np

# water cation, PBE0/3-21G, aux-def2-svp, G0W0 seed, ppm, QSGW (Hartree)
REF_ALPHA = {4: -1.04470723, 5: -0.11776675}
REF_BETA = {3: -0.99636316, 4: -0.38532105}
REF_XU = [0.07935058, 0.25857025, 0.51120783]


def read(path):
    with h5py.File(path, "r") as f:
        q = f["QMdata"]
        out = {"qsgw": int(q.attrs["is_qsgw"][0]) if "is_qsgw" in q.attrs
               else 0,
               "qpmin": int(q.attrs["qpmin"][0])}
        for s in ("alpha", "beta"):
            g = q["QPdiag_" + s]
            out["e_" + s] = g["eigenvalues"][()].ravel()
            out["U_" + s] = g["eigenvectors"][()]
        out["xu"] = q["BSE_uks"]["eigenvalues"][()].ravel()
    return out


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("qsgw", help="orb file of the GW + BSE run")
    parser.add_argument("bse", help="orb file of the BSE-only rerun")
    parser.add_argument("--atol", type=float, default=1e-4,
                        help="tolerance against the reference values (Ha)")
    args = parser.parse_args()
    a = read(args.qsgw)
    b = read(args.bse)
    ok = True
    for r in (a, b):
        if r["qsgw"] != 1:
            print("is_qsgw not set")
            ok = False
    for s in ("alpha", "beta"):
        U = a["U_" + s]
        dev = np.abs(U.T @ U - np.eye(U.shape[1])).max()
        print(f"{s}: max |U^T U - 1| = {dev:.1e}")
        ok &= dev < 1e-10
    for s, ref in (("alpha", REF_ALPHA), ("beta", REF_BETA)):
        for level, e in ref.items():
            d = abs(a["e_" + s][level - a["qpmin"]] - e)
            print(f"{s} level {level}: {a['e_' + s][level - a['qpmin']]:+.8f}"
                  f" (ref {e:+.8f})")
            ok &= d < args.atol
    n = len(REF_XU)
    dref = np.abs(a["xu"][:n] - REF_XU).max()
    drerun = np.abs(a["xu"] - b["xu"]).max()
    print(f"XU: max |run - ref| = {dref:.1e} Ha, max |run - BSE-only rerun| "
          f"= {drerun:.1e} Ha")
    ok &= dref < args.atol and drerun < 1e-8
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
