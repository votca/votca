"""Results of an orb file: levels, excitations, orbitals, densities."""

from __future__ import annotations

import xml.etree.ElementTree as ET
from dataclasses import dataclass
from functools import cached_property
from pathlib import Path
from typing import Dict, List, Optional

import h5py
import numpy as np
from ase.data import atomic_numbers

from ..utils import BOHR2ANG, H2EV
from .basis import Basis, overlap

SPIN_SYMBOL = {"alpha": "\u03b1", "beta": "\u03b2", "": ""}


def _plain(value):
    if isinstance(value, np.ndarray):
        value = value.ravel()[0] if value.size else None
    if isinstance(value, bytes):
        value = value.decode()
    return value.item() if isinstance(value, np.generic) else value


def _data(group, path) -> Optional[np.ndarray]:
    """Dataset as array, None if missing or empty (stored as 0 x 1)."""
    if path not in group:
        return None
    d = group[path][()]
    return None if d.size == 0 else d


def _vector(group, path):
    d = _data(group, path)
    return None if d is None else d.ravel()


@dataclass
class Transition:
    """One occupied-virtual pair of an excitation; weight = X^2 / |X|^2."""
    spin: str
    occupied: int
    virtual: int
    weight: float
    label: str


@dataclass
class NTO:
    """Pair of natural transition orbitals (AO coefficients)."""
    spin: str
    weight: float
    hole: np.ndarray
    particle: np.ndarray


class OrbFile:
    """An orb file written by dftgwbse. Energies in eV, positions in bohr
    (atoms.positions-like data in Angstrom are named so)."""

    def __init__(self, filename):
        self.path = Path(filename)
        with h5py.File(self.path, "r") as f:
            if "QMdata" not in f:
                raise ValueError(f"{filename}: no QMdata, not an orb file")
            q = f["QMdata"]
            self.attributes = {k: _plain(v) for k, v in q.attrs.items()}
            atoms = q["qmmolecule/qmatoms"][()].ravel()
            self.symbols = [_plain(a) for a in atoms["element"]]
            self.positions = np.stack(
                [atoms[f"pos{c}"] for c in "XYZ"], axis=1).astype(float)
            self.basis = Basis.from_hdf5(q["dft"])
            self._mos = {"alpha": _data(q, "mos/eigenvectors")}
            self.ks = {"alpha": _vector(q, "mos/eigenvalues") * H2EV}
            beta = _data(q, "mos_beta/eigenvectors")
            self.unrestricted = beta is not None
            if self.unrestricted:
                self._mos["beta"] = beta
                self.ks["beta"] = _vector(q, "mos_beta/eigenvalues") * H2EV
            self.qp: Dict[str, np.ndarray] = {}        # perturbative
            self.qp_diag: Dict[str, np.ndarray] = {}   # diagonalised
            self._qp_rotation: Dict[str, np.ndarray] = {}
            self._rpa_input: Dict[str, np.ndarray] = {}
            for spin in self.spins:
                end = f"_{spin}" if self.unrestricted else ""
                for store, path, scale in (
                        (self.qp, f"QPpert_energies{end}", H2EV),
                        (self.qp_diag, f"QPdiag{end}/eigenvalues", H2EV),
                        (self._rpa_input, f"RPA_inputenergies{end}", H2EV)):
                    v = _vector(q, path)
                    if v is not None:
                        store[spin] = v * scale
                v = _data(q, f"QPdiag{end}/eigenvectors")
                if v is not None:
                    self._qp_rotation[spin] = v
            self.states: Dict[str, StateSet] = {}
            self._read_states(q)
        self._read_summary()

    # --- general -----------------------------------------------------------
    @property
    def spins(self) -> List[str]:
        return ["alpha", "beta"] if self.unrestricted else ["alpha"]

    @property
    def numbers(self) -> List[int]:
        return [atomic_numbers[s] for s in self.symbols]

    @property
    def positions_angstrom(self) -> np.ndarray:
        return self.positions * BOHR2ANG

    @property
    def total_energy(self) -> float:
        """DFT total energy in Hartree."""
        return self.attributes.get("qm_energy")

    @property
    def is_qsgw(self) -> bool:
        return bool(self.attributes.get("is_qsgw", 0))

    def occupied(self, spin: str) -> int:
        """Number of occupied orbitals of a spin."""
        if not self.unrestricted:
            return self.attributes["occupied_levels"]
        return self.attributes[f"number_{spin}_electrons"]

    @property
    def qpmin(self) -> int:
        return self.attributes.get("qpmin", 0)

    @property
    def gw_method(self) -> str:
        """G0W0, evGW or QSGW, empty without GW. G0W0 and evGW differ in the
        energies that enter the RPA."""
        if not self.qp:
            return ""
        if self.is_qsgw:
            return "QSGW"
        start = self._rpa_input.get("alpha")
        ks = self.ks["alpha"]
        if start is None or np.allclose(start, ks[:len(start)], atol=1e-5):
            return "G0W0"
        # a scissor shift moves all virtual levels by the same amount
        shift = start - ks[:len(start)]
        n = self.occupied("alpha")
        if (np.abs(shift[:n]) < 1e-5).all() and np.ptp(shift[n:]) < 1e-5:
            return "G0W0"
        return "evGW"

    @property
    def functional(self) -> str:
        return str(self.attributes.get("XCFunctional") or "")

    @cached_property
    def overlap(self) -> np.ndarray:
        """AO overlap matrix, from the completeness of the MOs where these
        are complete."""
        C = self._mos["alpha"]
        if C.shape[0] == C.shape[1] and (np.abs(C).max(axis=0) > 0).all():
            return np.linalg.inv(C @ C.T)
        return overlap(self.basis, self.basis)

    @cached_property
    def reference_s2(self) -> Optional[float]:
        if not self.unrestricted:
            return None
        return self._reference_s2(self._mos["alpha"], self._mos["beta"])

    def _reference_s2(self, Ca, Cb) -> float:
        na, nb = self.occupied("alpha"), self.occupied("beta")
        m = 0.5 * (na - nb)
        S = Ca[:, :na].T @ self.overlap @ Cb[:, :nb]
        return float(m * (m + 1) + nb - (S * S).sum())

    # --- orbitals -----------------------------------------------------------
    def orbitals(self, spin: str = "alpha", kind: str = "ks") -> np.ndarray:
        """AO coefficients (columns). ks: Kohn-Sham; gw: those of the GW and
        BSE step (rotated in the GW window for QSGW, else Kohn-Sham)."""
        C = self._mos[spin]
        if kind == "ks" or not self.is_qsgw:
            return C
        U = self._qp_rotation[spin]
        C = C.copy()
        window = slice(self.qpmin, self.qpmin + U.shape[0])
        C[:, window] = C[:, window] @ U
        return C

    def level_name(self, index: int, spin: str) -> str:
        n = self.occupied(spin)
        if index < n:
            d = n - 1 - index
            name = "HOMO" + (f"\u2212{d}" if d else "")
        else:
            d = index - n
            name = "LUMO" + (f"+{d}" if d else "")
        return name + (SPIN_SYMBOL[spin] if self.unrestricted else "")

    def gw_energies(self, spin: str) -> Optional[np.ndarray]:
        """The quasiparticle energies of the method (QSGW: diagonalised)."""
        return (self.qp_diag if self.is_qsgw else self.qp).get(spin)

    def density_orbitals(self):
        """Occupied orbitals and weights of the DFT density."""
        C = [self._mos[s][:, :self.occupied(s)] for s in self.spins]
        factor = 1.0 if self.unrestricted else 2.0
        C = np.concatenate(C, axis=1)
        return C, np.full(C.shape[1], factor)

    def spin_density_orbitals(self, threshold: float = 5e-3):
        """Natural orbitals of the DFT spin density and their weights. The
        doubly occupied space cancels, so few are left."""
        Ca = self._mos["alpha"][:, :self.occupied("alpha")]
        Cb = self._mos["beta"][:, :self.occupied("beta")]
        s = Ca.T @ self.overlap @ Cb
        # beta orbitals outside the alpha space, in an orthonormal basis
        rest = Cb - Ca @ s
        metric = rest.T @ self.overlap @ rest
        e, V = np.linalg.eigh(metric)
        keep = e > 1e-10
        extra = rest @ V[:, keep] / np.sqrt(e[keep])
        B = np.concatenate([Ca, extra], axis=1)
        t = B.T @ self.overlap @ Cb
        D = -t @ t.T
        D[:Ca.shape[1], :Ca.shape[1]] += np.eye(Ca.shape[1])
        w, U = np.linalg.eigh(D)
        keep = np.abs(w) >= threshold
        return B @ U[:, keep], w[keep]

    # --- excitations --------------------------------------------------------
    def _read_states(self, q) -> None:
        a = self.attributes
        bse = dict(vmin=a.get("bse_vmin", 0), cmax=a.get("bse_cmax", 0),
                   tda=bool(a.get("useTDA", 0)), kind="gw")
        sources = [("bse_uks", q, "BSE_uks", bse, "transition_dipoles"),
                   ("bse_singlet", q, "BSE_singlet", bse,
                    "transition_dipoles"),
                   ("bse_triplet", q, "BSE_triplet", bse, None)]
        if "TDDFT" in q:
            g = q["TDDFT"]
            at = {k: _plain(v) for k, v in g.attrs.items()}
            td = dict(vmin=at["vmin"], cmax=at["cmax"], tda=bool(at["tda"]),
                      kind="ks")
            sources += [("tddft_uks", g, "uks", td, "transition_dipoles"),
                        ("tddft_singlet", g, "singlets", td,
                         "transition_dipoles"),
                        ("tddft_triplet", g, "triplets", td, None)]
        for name, group, path, window, dipoles in sources:
            omega = _vector(group, f"{path}/eigenvalues")
            X = _data(group, f"{path}/eigenvectors")
            if omega is None or X is None:
                continue
            Y = _data(group, f"{path}/eigenvectors2")
            d = None
            if dipoles and dipoles in group:
                n = len(group[dipoles])
                d = [group[dipoles][f"ind{i}"][()].ravel() for i in range(n)]
                d = np.array(d) if d else None
            self.states[name] = StateSet(self, name, omega * H2EV, X, Y, d,
                                         **window)

    def _read_summary(self) -> None:
        """Symmetry labels: <name>_summary.xml next to the orb file. Used
        only where its energies are those of the orb file."""
        self.point_group = ""
        self.level_symmetry: Dict[str, Dict[int, str]] = {}
        candidate = self.path.with_name(self.path.stem + "_summary.xml")
        if not candidate.is_file():
            return
        try:
            root = ET.parse(candidate).getroot()
        except ET.ParseError:
            return
        tags = {"exciton_uks": "bse_uks", "singlets": "bse_singlet",
                "triplets": "bse_triplet", "tddft_uks": "tddft_uks",
                "tddft_singlets": "tddft_singlet",
                "tddft_triplets": "tddft_triplet"}
        for element in root.iter():
            self.point_group = (self.point_group
                                or element.get("point_group", ""))
            if element.tag in ("dft_alpha", "dft_beta", "dft"):
                spin = "beta" if element.tag == "dft_beta" else "alpha"
                self.level_symmetry[spin] = {
                    int(l.get("number")): l.get("sym")
                    for l in element.findall("level") if l.get("sym")}
            states = self.states.get(tags.get(element.tag, ""))
            if states is None:
                continue
            for level in element.findall("level"):
                i = int(level.get("number")) - 1
                omega = level.findtext("omega")
                sym = level.findtext("sym") or level.get("sym")
                if (sym and omega and i < len(states)
                        and abs(float(omega) - states.energies[i]) < 1e-3):
                    states.symmetry[i] = sym.strip()

    # --- text ---------------------------------------------------------------
    @property
    def formula(self) -> str:
        count: Dict[str, int] = {}
        for s in self.symbols:
            count[s] = count.get(s, 0) + 1
        first = [s for s in ("C", "H") if s in count and "C" in count]
        order = first + sorted(s for s in count if s not in first)
        return "".join(s + (str(count[s]) if count[s] > 1 else "")
                       for s in order)


class StateSet:
    """Excitations of one kind (BSE or TDDFT; UKS, singlets, triplets)."""

    TITLES = {"bse_uks": "{gw}-BSE", "bse_singlet": "{gw}-BSE singlets",
              "bse_triplet": "{gw}-BSE triplets", "tddft_uks": "TDDFT",
              "tddft_singlet": "TDDFT singlets",
              "tddft_triplet": "TDDFT triplets"}

    def __init__(self, orb: OrbFile, name: str, energies, X, Y, dipoles,
                 vmin: int, cmax: int, tda: bool, kind: str):
        self.orb, self.name, self.energies = orb, name, energies
        self.X, self.Y = X, Y
        self.dipoles = dipoles
        self.vmin, self.cmax, self.tda, self.kind = vmin, cmax, tda, kind
        self.symmetry = [""] * len(energies)
        size = sum(o * v for _, o, v in self.blocks)
        if X.shape != (size, len(energies)):
            raise ValueError(
                f"{orb.path}: {name} amplitudes {X.shape} do not match the "
                f"orbital window ({size} transitions)")

    def __len__(self) -> int:
        return len(self.energies)

    @property
    def title(self) -> str:
        t = self.TITLES[self.name].format(gw=self.orb.gw_method or "GW")
        return t + (" (TDA)" if self.tda else "")

    @property
    def blocks(self):
        """(spin, occupied, virtual) sizes in the order of the amplitudes."""
        out = []
        spins = self.orb.spins if self.name.endswith("uks") else ["alpha"]
        for spin in spins:
            n = self.orb.occupied(spin)
            out.append((spin, n - self.vmin, self.cmax - n + 1))
        return out

    def amplitudes(self, i: int, part: str = "X") -> Dict[str, np.ndarray]:
        """X or Y of state i as (occupied, virtual) matrices per spin,
        scaled so that the X of both spins together have norm 1."""
        source = self.X if part == "X" else self.Y
        if source is None:
            return {}
        norm = np.linalg.norm(self.X[:, i])
        out, start = {}, 0
        for spin, o, v in self.blocks:
            out[spin] = source[start:start + o * v, i].reshape(o, v) / norm
            start += o * v
        return out

    @cached_property
    def oscillator_strengths(self) -> Optional[np.ndarray]:
        if self.dipoles is None:
            return None
        f = np.full(len(self), np.nan)
        n = min(len(self), len(self.dipoles))
        f[:n] = (2 / 3 * self.energies[:n] / H2EV
                 * (self.dipoles[:n] ** 2).sum(axis=1))
        return f

    @cached_property
    def s2(self) -> Optional[np.ndarray]:
        """<S^2> of each UKS excitation from its X part (as
        Orbitals::ExcitonUKSSpinSquared; approximate without TDA)."""
        if not self.name.endswith("uks"):
            return None
        orb = self.orb
        Ca, Cb = (orb.orbitals(s, self.kind) for s in ("alpha", "beta"))
        na, nb = orb.occupied("alpha"), orb.occupied("beta")
        S = Ca.T @ orb.overlap @ Cb
        m = 0.5 * (na - nb)
        ref = m * (m + 1) + nb - (S[:na, :nb] ** 2).sum()
        o_a, v_a = slice(self.vmin, na), slice(na, self.cmax + 1)
        o_b, v_b = slice(self.vmin, nb), slice(nb, self.cmax + 1)
        Q, R = S[:, :nb] @ S[:, :nb].T, S[:na].T @ S[:na]
        out = np.empty(len(self))
        for i in range(len(self)):
            x = self.amplitudes(i)
            xa, xb = x["alpha"], x["beta"]
            out[i] = ref - (
                (Q[v_a, v_a] * (xa.T @ xa)).sum()
                - (Q[o_a, o_a] * (xa @ xa.T)).sum()
                + (R[v_b, v_b] * (xb.T @ xb)).sum()
                - (R[o_b, o_b] * (xb @ xb.T)).sum()
                + 2 * (xa * (S[o_a, o_b] @ xb @ S[v_a, v_b].T)).sum())
        return out

    def transitions(self, i: int, threshold: float = 0.02
                    ) -> List[Transition]:
        """Transitions with at least this weight, largest first."""
        out = []
        for spin, x in self.amplitudes(i).items():
            n = self.orb.occupied(spin)
            for o, v in zip(*np.nonzero(x * x >= threshold)):
                occ, virt = int(o) + self.vmin, int(v) + n
                out.append(Transition(
                    spin, occ, virt, float(x[o, v] ** 2),
                    f"{self.orb.level_name(occ, spin)} \u2192 "
                    f"{self.orb.level_name(virt, spin)}"))
        return sorted(out, key=lambda t: -t.weight)

    def _svd(self, i: int, part: str):
        for spin, x in self.amplitudes(i, part).items():
            if x.size:
                U, s, Vt = np.linalg.svd(x, full_matrices=False)
                yield spin, U, s * s, Vt.T

    def ntos(self, i: int, threshold: float = 0.01) -> List[NTO]:
        """Natural transition orbitals of the X part, largest first."""
        out = []
        for spin, U, w, V in self._svd(i, "X"):
            C = self.orb.orbitals(spin, self.kind)
            n = self.orb.occupied(spin)
            k = int((w >= threshold).sum())
            holes = C[:, self.vmin:n] @ U[:, :k]
            particles = C[:, n:self.cmax + 1] @ V[:, :k]
            out += [NTO(spin, float(w[j]), holes[:, j], particles[:, j])
                    for j in range(k)]
        return sorted(out, key=lambda t: -t.weight)

    def density_orbitals(self, i: int, what: str = "difference",
                         threshold: float = 1e-3):
        """Orbitals and weights of a density of state i: hole, electron or
        difference (electron - hole; unrelaxed, with the Y part)."""
        holes, electrons = [], []
        for part, sign in (("X", 1.0), ("Y", -1.0)):
            for spin, U, w, V in self._svd(i, part):
                C = self.orb.orbitals(spin, self.kind)
                n = self.orb.occupied(spin)
                k = w >= threshold
                occ = C[:, self.vmin:n] @ U[:, k]
                virt = C[:, n:self.cmax + 1] @ V[:, k]
                holes.append((occ if part == "X" else virt, sign * w[k]))
                electrons.append((virt if part == "X" else occ, sign * w[k]))
        norm = 1.0
        if self.Y is not None:
            # stored with X^2 - Y^2 = 1, amplitudes() scales X to 1
            norm = sum(w.sum() for _, w in holes)
        chosen = {"hole": [(c, w / norm) for c, w in holes],
                  "electron": [(c, w / norm) for c, w in electrons]}
        chosen["difference"] = chosen["electron"] + [
            (c, -w) for c, w in chosen["hole"]]
        return (np.concatenate([c for c, _ in chosen[what]], axis=1),
                np.concatenate([w for _, w in chosen[what]]))
