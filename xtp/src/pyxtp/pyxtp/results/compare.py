"""Pairing of the excitations of two calculations by their character."""

from __future__ import annotations

from dataclasses import dataclass
from typing import List, Optional

import numpy as np
from scipy.optimize import linear_sum_assignment

from .basis import overlap
from .orbfile import StateSet


@dataclass
class Pair:
    first: int
    second: Optional[int]    # None: no counterpart
    overlap: float           # |<X_1|X_2>|, 0 to 1


def amplitude_overlaps(a: StateSet, b: StateSet) -> np.ndarray:
    """|<X_i|X_j>| of all pairs of states. The amplitudes of b are written
    in the orbitals of a (signed amplitudes, so that states of the same
    configuration are told apart); basis set and geometry may differ as
    long as the molecule has the same orientation."""
    if a.orb.symbols != b.orb.symbols:
        raise ValueError("the files contain different molecules")
    if [s for s, _, _ in a.blocks] != [s for s, _, _ in b.blocks]:
        raise ValueError("restricted and unrestricted calculations cannot "
                         "be compared state by state")
    same = (a.orb.basis.name == b.orb.basis.name
            and np.allclose(a.orb.positions, b.orb.positions, atol=1e-5))
    S = a.orb.overlap if same else overlap(a.orb.basis, b.orb.basis)
    result = np.zeros((len(a), len(b)))
    xa = [a.amplitudes(i) for i in range(len(a))]
    xb = [b.amplitudes(j) for j in range(len(b))]
    for spin, _, _ in a.blocks:
        Ca, Cb = a.orb.orbitals(spin, a.kind), b.orb.orbitals(spin, b.kind)
        n, m = a.orb.occupied(spin), b.orb.occupied(spin)
        occ = Ca[:, a.vmin:n].T @ S @ Cb[:, b.vmin:m]
        virt = Ca[:, n:a.cmax + 1].T @ S @ Cb[:, m:b.cmax + 1]
        moved = np.array([(occ @ x[spin] @ virt.T).ravel() for x in xb])
        result += np.array([x[spin].ravel() for x in xa]) @ moved.T
    return np.abs(result)


def pair_states(a: StateSet, b: StateSet, threshold: float = 0.5
                ) -> List[Pair]:
    """Counterpart in b of every state of a: the assignment with the largest
    total overlap, with a small energy term for ties. Pairs below the
    threshold are given as unpaired (with the overlap of the best state)."""
    S = amplitude_overlaps(a, b)
    cost = -S + 0.02 * np.abs(a.energies[:, None] - b.energies[None, :])
    partner = dict(zip(*(k.tolist() for k in linear_sum_assignment(cost))))
    pairs = []
    for i in range(len(a)):
        j = partner.get(i)
        if j is None or S[i, j] < threshold:
            pairs.append(Pair(i, None, float(S[i].max())))
        else:
            pairs.append(Pair(i, j, float(S[i, j])))
    return pairs
