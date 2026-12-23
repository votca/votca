"""Orbitals and densities on a regular grid, cube files."""

from __future__ import annotations

from dataclasses import dataclass
from typing import Optional, Tuple

import numpy as np

from .basis import Basis, solid_harmonics


@dataclass
class Grid:
    """Regular grid; origin and spacing in bohr."""
    origin: np.ndarray
    spacing: float
    shape: Tuple[int, int, int]

    @classmethod
    def around(cls, positions, padding: float = 8.0, spacing: float = 0.35,
               max_points: int = 1_500_000) -> "Grid":
        """Box around the atoms (bohr); the spacing is increased if the box
        would have more than max_points."""
        positions = np.asarray(positions, dtype=float)
        low = positions.min(axis=0) - padding
        extent = positions.max(axis=0) + padding - low
        spacing = max(spacing, (np.prod(extent) / max_points) ** (1 / 3))
        shape = tuple(int(np.ceil(e / spacing)) + 1 for e in extent)
        centre = low + 0.5 * extent
        origin = centre - 0.5 * spacing * (np.array(shape) - 1)
        return cls(origin, spacing, shape)

    def axes(self):
        return [self.origin[k] + self.spacing * np.arange(self.shape[k])
                for k in range(3)]

    @property
    def volume_element(self) -> float:
        return self.spacing ** 3


def evaluate(basis: Basis, coefficients: np.ndarray, grid: Grid,
             weights: Optional[np.ndarray] = None,
             threshold: float = 1e-6) -> np.ndarray:
    """Orbitals sum_mu C(mu, k) chi_mu on the grid, shape (k, nx, ny, nz).

    With weights: the density sum_k w_k |psi_k|^2, shape (nx, ny, nz), built
    in batches so that many orbitals do not need to be held at once."""
    C = np.asarray(coefficients, dtype=np.float32)
    C = C[:, None] if C.ndim == 1 else C
    if weights is not None:
        rho = np.zeros(grid.shape, dtype=np.float32)
        weights = np.asarray(weights, dtype=np.float32)
        batch = max(1, int(1.0e8 // np.prod(grid.shape)))
        for i in range(0, C.shape[1], batch):
            psi = evaluate(basis, C[:, i:i + batch], grid,
                           threshold=threshold)
            rho += np.einsum("k,kxyz->xyz", weights[i:i + batch], psi * psi)
        return rho
    psi = np.zeros((C.shape[1],) + tuple(grid.shape), dtype=np.float32)
    axes = grid.axes()
    for s in basis.shells:
        c = C[s.start:s.start + 2 * s.l + 1]
        size = np.abs(s.coeffs).max() * np.abs(c).max()
        if size < threshold:
            continue
        # r^l exp(-alpha r^2) below the threshold outside this radius
        alpha = s.alphas.min()
        radius = np.sqrt(np.log(size / threshold) / alpha)
        for _ in range(3 if s.l else 0):
            radius = np.sqrt(np.log(size * max(radius, 1.) ** s.l / threshold)
                             / alpha)
        window, local = [], []
        for k in range(3):
            d = axes[k] - s.pos[k]
            i0, i1 = np.searchsorted(d, [-radius, radius])
            window.append(slice(i0, i1))
            local.append(d[i0:i1].astype(np.float32))
        if any(len(d) == 0 for d in local):
            continue
        x, y, z = local
        radial = np.zeros((len(x), len(y), len(z)), dtype=np.float32)
        for a, contr in zip(s.alphas, s.coeffs):
            gx, gy, gz = (np.exp(-a * d * d) for d in local)
            radial += np.float32(contr) * gx[:, None, None] * (
                gy[:, None] * gz[None, :])
        angular = np.array(solid_harmonics(
            s.l, x[:, None, None], y[None, :, None], z[None, None, :]),
            dtype=np.float32)
        psi[(slice(None), *window)] += np.tensordot(
            c.T, angular, axes=1) * radial
    return psi


def isovalue(values: np.ndarray, fraction: float, squared: bool) -> float:
    """Isovalue whose surface encloses the given fraction of |values|
    (squared: of values^2, for orbitals)."""
    v = np.abs(values).ravel()
    dens = v * v if squared else v
    order = np.sort(dens)[::-1]
    total = np.cumsum(order, dtype=np.float64)
    if total[-1] <= 0:
        return 0.0
    k = int(np.searchsorted(total, fraction * total[-1]))
    level = float(order[min(k, len(order) - 1)])
    return float(np.sqrt(level)) if squared else level


def write_cube(filename, values: np.ndarray, grid: Grid, numbers, positions,
               comment: str = "") -> None:
    """Gaussian cube file (positions in bohr)."""
    with open(filename, "w") as f:
        f.write("VOTCA-XTP, pyxtp.results\n")
        f.write(comment.replace("\n", " ") + "\n")
        f.write("%5d %12.6f %12.6f %12.6f\n" % (len(numbers), *grid.origin))
        for k in range(3):
            step = [0.0, 0.0, 0.0]
            step[k] = grid.spacing
            f.write("%5d %12.6f %12.6f %12.6f\n" % (grid.shape[k], *step))
        for n, p in zip(numbers, positions):
            f.write("%5d %12.6f %12.6f %12.6f %12.6f\n" % (n, n, *p))
        for plane in values:
            for row in plane:
                for i in range(0, len(row), 6):
                    f.write("".join("%13.5E" % v for v in row[i:i + 6])
                            + "\n")
