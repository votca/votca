"""pyxtp.inputs: options files from the option definitions of VOTCA."""
import pytest
from lxml import etree

from pyxtp.inputs import InputModel

WATER = ["O", "H", "H"]


@pytest.fixture
def model():
    m = InputModel()
    m["dftpackage.auxbasisset"] = "aux-def2-tzvp"
    return m


def paths(problems, error=True):
    return [p.path for p in problems if p.error == error]


@pytest.mark.parametrize("gw, mode, qsgw", [
    ("G0W0", "G0W0", "false"), ("evGW", "evGW", "false"),
    ("QSGW", "G0W0", "true")])
def test_methods(model, gw, mode, qsgw):
    model.apply_method(tddft=True, gw=gw)
    assert model["tasks"] == "input,dft,parse,tddft,gwbse"
    assert (model["gwbse.gw.mode"], model["gwbse.gw.do_qsgw"]) == (mode, qsgw)
    assert model.gw == gw and model.runs_tddft
    assert model.check(WATER) == []


def test_dft_only_has_no_gwbse_section(model):
    model.apply_method()
    root = etree.fromstring(model.to_xml().encode())
    assert root.find(".//gwbse") is None and root.find(".//tddft") is None


def test_round_trip(model, tmp_path):
    model.apply_method(tddft=True, gw="QSGW")
    model["dftpackage.charge"] = 1
    model["dftpackage.spin"] = 2
    model["gwbse.gw.qsgw_srg_s"] = 700
    model.write(tmp_path / "options.xml")
    other = InputModel()
    assert other.read(tmp_path / "options.xml") == []
    assert other.values == model.values


def test_unknown_and_free_options(tmp_path):
    f = tmp_path / "options.xml"
    f.write_text("<options><dftgwbse><nonsense>1</nonsense><dftpackage><orca>"
                 "<scf>MaxIter 300</scf></orca></dftpackage></dftgwbse>"
                 "</options>")
    m = InputModel()
    assert m.read(f) == ["nonsense"]
    assert "<scf>MaxIter 300</scf>" in m.to_xml()


def test_checks(model):
    model["dftpackage.spin"] = 2
    assert paths(model.check(WATER)) == ["dftpackage.spin"]
    model["dftpackage.charge"] = 1
    assert model.check(WATER) == []
    model["gwbse.bse.exctotal"] = -3
    assert paths(model.check(WATER)) == ["gwbse.bse.exctotal"]
    model["gwbse.bse.exctotal"] = 5
    model["dftpackage.basisset"] = "none-such"
    assert paths(model.check(WATER), False) == ["dftpackage.basisset"]
