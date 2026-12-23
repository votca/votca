"""AO basis of an orb file: shell values and overlaps.

Functions, order and normalisation are those of AOShell::EvalAOspace
(libint order m = -l..l, s to g).
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import List

import numpy as np

L_MAX = 4


def solid_harmonics(l: int, x, y, z) -> list:
    """The 2l+1 angular polynomials of a shell, without the radial factor
    (2 alpha)^(l/2)-type prefactors, see radial_factor."""
    if l == 0:
        return [np.ones_like(x * y * z)]
    if l == 1:
        return [y * np.ones_like(x * z), z * np.ones_like(x * y),
                x * np.ones_like(y * z)]
    xx, yy, zz = x * x, y * y, z * z
    r2 = xx + yy + zz
    if l == 2:
        return [2 * x * y * np.ones_like(z), 2 * y * z * np.ones_like(x),
                (3 * zz - r2) / np.sqrt(3.), 2 * x * z * np.ones_like(y),
                (xx - yy) * np.ones_like(z)]
    if l == 3:
        f1, f2, f3 = 2 / np.sqrt(15.), np.sqrt(2. / 5.), np.sqrt(2. / 3.)
        return [f3 * y * (3 * xx - yy) * np.ones_like(z), 4 * x * y * z,
                f2 * y * (5 * zz - r2), f1 * z * (5 * zz - 3 * r2),
                f2 * x * (5 * zz - r2), 2 * z * (xx - yy),
                f3 * x * (xx - 3 * yy) * np.ones_like(z)]
    if l == 4:
        f1, f2 = 1 / np.sqrt(35.), 4 / np.sqrt(14.)
        f3, f4 = 2 / np.sqrt(7.), 2 * np.sqrt(2.)
        return [4 * x * y * (xx - yy) * np.ones_like(z),
                f4 * y * z * (3 * xx - yy), 2 * f3 * x * y * (7 * zz - r2),
                f2 * y * z * (7 * zz - 3 * r2),
                f1 * (35 * zz * zz - 30 * zz * r2 + 3 * r2 * r2),
                f2 * x * z * (7 * zz - 3 * r2),
                f3 * (xx - yy) * (7 * zz - r2), f4 * x * z * (xx - 3 * yy),
                (xx * xx - 6 * xx * yy + yy * yy) * np.ones_like(z)]
    raise NotImplementedError(f"shells with l = {l} (only s to g)")


def radial_factor(l: int, alpha):
    """Prefactor of a normalised primitive for solid_harmonics."""
    norm = (2 * alpha / np.pi) ** 0.75
    return norm * {0: 1.0, 1: 2 * alpha ** 0.5, 2: 2 * alpha,
                   3: 2 * alpha ** 1.5,
                   4: 2 / np.sqrt(3.) * alpha ** 2}[l]


@dataclass
class Shell:
    atom: int
    l: int
    start: int
    pos: np.ndarray       # bohr
    alphas: np.ndarray
    coeffs: np.ndarray    # contraction times radial_factor


class Basis:
    """Shells of the table QMdata/dft/Contractions."""

    def __init__(self, name: str, size: int, shells: List[Shell]):
        self.name, self.size, self.shells = name, size, shells

    @classmethod
    def from_hdf5(cls, group) -> "Basis":
        table = group["Contractions"][()].ravel()
        name = group.attrs["name"]
        name = name[0] if isinstance(name, (np.ndarray, list)) else name
        name = name.decode() if isinstance(name, bytes) else str(name)
        shells = []
        for start in np.unique(table["startidx"]):
            rows = table[table["startidx"] == start]
            l = int(rows["L"][0])
            if l > L_MAX:
                raise NotImplementedError(
                    f"basis {name}: shells with l = {l} (only s to g)")
            alphas = rows["decay"].astype(float)
            shells.append(Shell(
                int(rows["atomidx"][0]), l, int(start),
                np.array([rows[f"pos.{c}"][0] for c in "xyz"], dtype=float),
                alphas, rows["contr"] * radial_factor(l, alphas)))
        size = sum(2 * s.l + 1 for s in shells)
        return cls(name, size, shells)

    def primitives(self, l: int):
        """All primitives of angular momentum l: positions, exponents,
        coefficients and the index of the shell's first function."""
        shells = [s for s in self.shells if s.l == l]
        if not shells:
            return None
        return (np.concatenate([np.tile(s.pos, (len(s.alphas), 1))
                                for s in shells]),
                np.concatenate([s.alphas for s in shells]),
                np.concatenate([s.coeffs for s in shells]),
                np.concatenate([np.full(len(s.alphas), s.start)
                                for s in shells]))


def overlap(a: Basis, b: Basis, cutoff: float = 30.0) -> np.ndarray:
    """Overlap matrix <a|b>, also between different basis sets or
    geometries. Gauss-Hermite quadrature in the centre of each pair of
    primitives, exact for the polynomials that occur."""
    result = np.zeros((a.size, b.size))
    for la in range(L_MAX + 1):
        pa = a.primitives(la)
        if pa is None:
            continue
        for lb in range(L_MAX + 1):
            pb = b.primitives(lb)
            if pb is None:
                continue
            t, w = np.polynomial.hermite.hermgauss((la + lb) // 2 + 1)
            tx, ty, tz = (g.ravel() for g in np.meshgrid(t, t, t,
                                                         indexing="ij"))
            wt = (w[:, None, None] * w[None, :, None] * w[None, None, :]
                  ).ravel()
            rb, eb, cb, sb = pb
            for ra, ea, ca, sa in zip(*pa):
                p = ea + eb
                expo = ea * eb / p * ((rb - ra) ** 2).sum(axis=1)
                keep = expo < cutoff
                if not keep.any():
                    continue
                p, expo = p[keep], expo[keep]
                rbk = rb[keep]
                centre = (ea * ra + eb[keep, None] * rbk) / p[:, None]
                step = 1 / np.sqrt(p)[:, None]
                pts = [centre[:, k, None] + step * q
                       for k, q in enumerate((tx, ty, tz))]
                fa = np.array(solid_harmonics(
                    la, *(pts[k] - ra[k] for k in range(3))))
                fb = np.array(solid_harmonics(
                    lb, *(pts[k] - rbk[:, k, None] for k in range(3))))
                pre = ca * cb[keep] * np.exp(-expo) * p ** -1.5
                block = np.einsum("mpq,npq->pmn", fa * wt, fb,
                                  optimize=True) * pre[:, None, None]
                cols = sb[keep][:, None] + np.arange(2 * lb + 1)
                for m in range(2 * la + 1):
                    np.add.at(result[sa + m], cols, block[:, m, :])
    return result
