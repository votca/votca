"""Input files of dftgwbse from the option definitions of VOTCA.

    model = InputModel()
    model.apply_method(tddft=True, gw="QSGW")
    model["dftpackage.basisset"] = "def2-tzvp"
    problems = model.check(atoms)
    model.write("options.xml")

The options, their defaults, help texts and allowed values come from the XML
files in VOTCASHARE, so new options of the code appear here by themselves.
Only values that differ from the default are written.
"""

from __future__ import annotations

import os
import re
import shutil
from dataclasses import dataclass, field
from pathlib import Path
from typing import Dict, Iterator, List, Optional

from ase.data import atomic_numbers
from lxml import etree

from .xml_editor import insert_linked_xmlfiles

BOOL = ("true", "false")
_NUMBER = {
    "float": r"[+-]?(\d+\.?\d*|\.\d+)([eE][+-]?\d+)?",
    "float+": r"\+?(\d+\.?\d*|\.\d+)([eE][+-]?\d+)?",
    "int": r"[+-]?\d+",
    "int+": r"\+?\d+",
}


def find_votcashare() -> Path:
    """Directory with the option files: VOTCASHARE, or next to xtp_tools."""
    candidates = []
    if os.environ.get("VOTCASHARE"):
        candidates.append(Path(os.environ["VOTCASHARE"]))
    tool = shutil.which("xtp_tools")
    if tool:
        candidates.append(Path(tool).resolve().parent.parent
                          / "share" / "votca")
    for c in candidates:
        if (c / "xtp" / "xml" / "dftgwbse.xml").is_file():
            return c
    raise FileNotFoundError(
        "The VOTCA option files were not found. Source VOTCARC.bash or set "
        "VOTCASHARE to <install prefix>/share/votca.")


@dataclass
class Option:
    """One option or section of the option files."""
    name: str
    path: str                      # e.g. gwbse.gw.mode
    help: str = ""
    default: str = ""              # empty: optional without default
    unit: str = ""
    kind: str = "text"             # text, bool, choice, list, float, int, ...
    choices: List[str] = field(default_factory=list)
    children: List["Option"] = field(default_factory=list)
    free: bool = False             # section that takes any keyword (orca)

    @property
    def is_section(self) -> bool:
        return bool(self.children) or self.free

    def leaves(self) -> Iterator["Option"]:
        if not self.is_section:
            yield self
        for c in self.children:
            yield from c.leaves()


def _option(element, path: str) -> Option:
    default = element.get("default") or ""
    opt = Option(element.tag, path, " ".join((element.get("help") or "")
                                             .split()),
                 "" if default in ("OPTIONAL", "REQUIRED") else default,
                 element.get("unit") or "")
    choices = (element.get("choices") or "").strip()
    if choices == "bool":
        opt.kind, opt.choices = "bool", list(BOOL)
    elif choices in _NUMBER:
        opt.kind = choices
    elif choices:
        opt.kind = "list" if choices.startswith("[") else "choice"
        opt.choices = [c.strip() for c in choices.strip("[]").split(",")]
    opt.free = element.get("unchecked") is not None
    # lists of blocks (BSE fragments) are not covered by the form
    if element.get("list") is None:
        opt.children = [_option(c, f"{path}.{c.tag}" if path else c.tag)
                        for c in element if isinstance(c.tag, str)]
    else:
        opt.free = True
    return opt


def load_schema(share: Optional[Path] = None,
                calculator: str = "dftgwbse") -> Option:
    """Tree of all options of a calculator."""
    folder = Path(share or find_votcashare()) / "xtp" / "xml"
    tree = insert_linked_xmlfiles(
        etree.parse(str(folder / f"{calculator}.xml")), str(folder))
    return _option(tree.getroot().find(calculator), "")


@dataclass
class Problem:
    path: str
    message: str
    error: bool = True     # False: hint


class InputModel:
    """Values of the options; unset options have their default."""

    def __init__(self, share: Optional[Path] = None):
        self.share = Path(share or find_votcashare())
        self.schema = load_schema(self.share)
        self.options: Dict[str, Option] = {
            o.path: o for o in self.schema.leaves()}
        self.values: Dict[str, str] = {}
        # sections kept as read (orca keywords, BSE fragments)
        self.raw: Dict[str, object] = {}

    def __getitem__(self, path: str) -> str:
        return self.values.get(path, self.options[path].default)

    def __setitem__(self, path: str, value) -> None:
        option = self.options[path]
        value = str(value).strip()
        if isinstance(value, str) and option.kind == "bool":
            value = value.lower()
        if value == option.default:
            self.values.pop(path, None)
        else:
            self.values[path] = value

    def is_default(self, path: str) -> bool:
        return path not in self.values

    # --- method -------------------------------------------------------------
    def apply_method(self, tddft: bool = False, gw: str = "",
                     bse: bool = True) -> None:
        """Tasks and GW options of a method; gw: "", G0W0, evGW or QSGW."""
        tasks = ["input", "dft", "parse"]
        tasks += ["tddft"] if tddft else []
        tasks += ["gwbse"] if gw else []
        self["tasks"] = ",".join(tasks)
        if gw:
            self["gwbse.tasks"] = "all" if bse else "gw"
            # QSGW starts from a G0W0 step
            self["gwbse.gw.mode"] = "evGW" if gw == "evGW" else "G0W0"
            self["gwbse.gw.do_qsgw"] = "true" if gw == "QSGW" else "false"

    @property
    def gw(self) -> str:
        if "gwbse" not in self.task_list:
            return ""
        if self["gwbse.gw.do_qsgw"] == "true":
            return "QSGW"
        return self["gwbse.gw.mode"]

    @property
    def task_list(self) -> List[str]:
        return [t for t in re.split(r"[,\s]+", self["tasks"]) if t]

    @property
    def runs_tddft(self) -> bool:
        return "tddft" in self.task_list

    # --- basis sets ---------------------------------------------------------
    def basis_sets(self, auxiliary: bool = False) -> List[str]:
        folder = self.share / "xtp" / "basis_sets"
        names = sorted(p.stem for p in folder.glob("*.xml"))
        return [n for n in names if n.startswith("aux-") == auxiliary]

    def basis_elements(self, name: str) -> Optional[set]:
        """Elements in a basis set, None if there is no such file."""
        path = self.share / "xtp" / "basis_sets" / f"{name}.xml"
        if not path.is_file():
            return None
        root = etree.parse(str(path)).getroot()
        return {e.get("name") for e in root.iter("element")}

    # --- checks -------------------------------------------------------------
    def check_value(self, path: str) -> Optional[str]:
        """Error message for the value of an option, None if it is fine."""
        o, value = self.options[path], self[path]
        if value == "":
            return None
        if o.kind in _NUMBER:
            if not re.fullmatch(_NUMBER[o.kind], value):
                sort = "whole number" if o.kind.startswith("int") else "number"
                sign = ", not negative" if o.kind.endswith("+") else ""
                return f"must be a {sort}{sign}"
        elif o.kind in ("choice", "bool") and value not in o.choices:
            return "must be one of " + ", ".join(o.choices)
        elif o.kind == "list":
            bad = [w for w in re.split(r"[,\s]+", value)
                   if w and w not in o.choices]
            if bad:
                return f"unknown: {', '.join(bad)}"
        return None

    def check(self, symbols=None) -> List[Problem]:
        """Problems of the input for a molecule (list of elements)."""
        out = [Problem(p, m) for p in self.values
               if (m := self.check_value(p)) is not None]
        if out:
            return out
        spin = int(self["dftpackage.spin"])
        xtp = self["dftpackage.name"] == "xtp"
        if spin < 1:
            out.append(Problem("dftpackage.spin",
                               "the multiplicity is at least 1"))
        if symbols:
            electrons = (sum(atomic_numbers[s] for s in symbols)
                         - int(self["dftpackage.charge"]))
            if electrons < 1:
                out.append(Problem("dftpackage.charge", "no electrons left"))
            elif (electrons + spin) % 2 == 0:
                out.append(Problem(
                    "dftpackage.spin",
                    f"{electrons} electrons cannot have multiplicity {spin}"))
            for path in ("dftpackage.basisset", "dftpackage.auxbasisset"):
                if not self[path] or not xtp:
                    continue
                known = self.basis_elements(self[path])
                if known is None:
                    out.append(Problem(path, f"no basis set {self[path]} in "
                                             "VOTCA (a file in the run "
                                             "directory works, too)", False))
                    continue
                missing = sorted(set(symbols) - known)
                if missing:
                    out.append(Problem(path, f"{self[path]} has no "
                                             f"{', '.join(missing)}"))
        if xtp and not self["dftpackage.auxbasisset"]:
            out.append(Problem(
                "dftpackage.auxbasisset",
                "without an auxiliary basis the DFT uses exact four-centre "
                "integrals (slow)", False))
        sigma = self["gwbse.gw.sigma_integrator"]
        if self.gw == "QSGW" and sigma == "cda":
            out.append(Problem("gwbse.gw.sigma_integrator",
                               "QSGW does not work with cda"))
        if self.gw and spin > 1 and sigma == "ppmk":
            out.append(Problem("gwbse.gw.sigma_integrator",
                               "ppmk is for closed shells"))
        return out

    # --- files --------------------------------------------------------------
    def to_xml(self) -> str:
        """The options file."""
        root = etree.Element("options")
        section = etree.SubElement(root, self.schema.name)

        def add(option: Option, parent) -> None:
            for o in option.children:
                if o.path in self.raw:
                    parent.append(etree.fromstring(
                        etree.tostring(self.raw[o.path])))
                elif o.is_section:
                    child = etree.SubElement(parent, o.name)
                    add(o, child)
                    if len(child) == 0:
                        parent.remove(child)
                elif o.path in self.values:
                    etree.SubElement(parent, o.name).text = self.values[o.path]

        # the settings that define a calculation are always written
        always = ["job_name", "dftpackage.name", "dftpackage.charge",
                  "dftpackage.spin", "dftpackage.basisset",
                  "dftpackage.functional", "tasks"]
        if self.gw:
            always += ["gwbse.gw.mode", "gwbse.gw.sigma_integrator",
                       "gwbse.bse.exctotal"]
        if self.runs_tddft:
            always.append("tddft.nroots")
        saved = dict(self.values)
        for path in always:
            self.values.setdefault(path, self.options[path].default)
        try:
            add(self.schema, section)
        finally:
            self.values = saved
        etree.indent(root, space="  ")
        return ('<?xml version="1.0"?>\n'
                + etree.tostring(root, encoding="unicode") + "\n")

    def write(self, filename) -> None:
        Path(filename).write_text(self.to_xml())

    def read(self, filename) -> List[str]:
        """Take over an options file; returns the entries that VOTCA does
        not know (they are dropped)."""
        parser = etree.XMLParser(remove_comments=True)
        root = etree.parse(str(filename), parser).getroot()
        section = root.find(self.schema.name)
        if root.tag != "options" or section is None:
            raise ValueError(f"{filename} is not an options file of "
                             f"{self.schema.name}")
        values, raw, unknown = {}, {}, []

        def walk(element, option: Option) -> None:
            known = {c.name: c for c in option.children}
            for e in element:
                o = known.get(e.tag)
                if o is None:
                    unknown.append(f"{option.path}.{e.tag}".lstrip("."))
                elif o.free:
                    raw[o.path] = e
                elif o.is_section:
                    walk(e, o)
                else:
                    values[o.path] = (e.text or "").strip()

        walk(section, self.schema)
        self.values, self.raw = {}, raw
        for path, value in values.items():
            self[path] = value
        return unknown
