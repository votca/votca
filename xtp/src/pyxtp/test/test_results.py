"""pyxtp.results on a UKS run of H2O+ (QSGW-BSE and TDDFT, def2-svp)."""
import shutil
import xml.etree.ElementTree as ET
from pathlib import Path

import numpy as np
import pytest

pytest.importorskip("scipy")

from pyxtp.results import (Grid, OrbFile, describe, evaluate,  # noqa: E402
                           overlap, pair_states)

HERE = Path(__file__).parent
ORB = HERE / "water_cation.orb"


@pytest.fixture(scope="module")
def orb():
    return OrbFile(ORB)


def summary(tag, entry):
    root = ET.parse(HERE / "water_cation_summary.xml").getroot()
    return np.array([float(l.findtext(entry))
                     for l in root.find(f".//{tag}")])


def test_general(orb):
    assert orb.formula == "H2O"
    assert orb.unrestricted and orb.is_qsgw and orb.gw_method == "QSGW"
    assert (orb.occupied("alpha"), orb.occupied("beta")) == (5, 4)
    assert orb.level_name(4, "beta").startswith("LUMO")
    assert set(orb.states) == {"bse_uks", "tddft_uks"}
    assert "QSGW-BSE" in describe(orb) and "TDDFT" in describe(orb)


@pytest.mark.parametrize("name, tag", [("bse_uks", "exciton_uks"),
                                       ("tddft_uks", "tddft_uks")])
def test_states_as_in_summary(orb, name, tag):
    """<S^2> and f recomputed here are those printed by VOTCA."""
    s = orb.states[name]
    assert np.allclose(s.energies, summary(tag, "omega"), atol=2e-6)
    assert np.allclose(s.s2, summary(tag, "S2"), atol=2e-6)
    assert np.allclose(s.oscillator_strengths, summary(tag, "f"), atol=2e-6)
    assert all(s.symmetry)


def test_analytic_overlap(orb):
    assert np.allclose(overlap(orb.basis, orb.basis), orb.overlap, atol=1e-8)


def test_orbitals_on_grid(orb):
    """Orthonormal on the grid: values, order and norm of the functions."""
    grid = Grid.around(orb.positions, 9.0, 0.2, 10_000_000)
    psi = evaluate(orb.basis, orb.orbitals("alpha", "gw")[:, 1:9], grid)
    gram = np.einsum("ixyz,jxyz->ij", psi, psi, optimize=True) \
        * grid.volume_element
    assert np.allclose(gram, np.eye(8), atol=5e-3)


def test_densities(orb):
    grid = Grid.around(orb.positions, 9.0, 0.25, 10_000_000)
    C, w = orb.spin_density_orbitals(1e-6)
    assert w.sum() == pytest.approx(1.0, abs=1e-6)
    s = orb.states["bse_uks"]
    for what, total in (("hole", 1), ("electron", 1), ("difference", 0)):
        C, w = s.density_orbitals(0, what, 1e-8)
        assert w.sum() == pytest.approx(total, abs=1e-5)
        rho = evaluate(orb.basis, C, grid, w)
        assert rho.sum() * grid.volume_element == pytest.approx(total,
                                                                abs=1e-2)


def test_ntos(orb):
    s = orb.states["tddft_uks"]
    ntos = s.ntos(1, 0.0)
    assert sum(n.weight for n in ntos) == pytest.approx(1.0)
    assert ntos[0].hole @ orb.overlap @ ntos[0].hole == pytest.approx(1.0)
    assert sum(t.weight for t in s.transitions(1, 0.0)) == pytest.approx(1.0)


def test_pairing(orb):
    bse, tddft = orb.states["bse_uks"], orb.states["tddft_uks"]
    for i, p in enumerate(pair_states(bse, bse)):
        assert p.second == i and p.overlap == pytest.approx(1.0)
    pairs = pair_states(bse, tddft)
    assert pairs[0].second == 0 and pairs[0].overlap > 0.9
    for p in pairs:
        if p.second is not None:
            assert bse.symmetry[p.first] == tddft.symmetry[p.second]


def test_without_summary(tmp_path):
    copy = tmp_path / "other.orb"
    shutil.copy(ORB, copy)
    assert not any(OrbFile(copy).states["bse_uks"].symmetry)
