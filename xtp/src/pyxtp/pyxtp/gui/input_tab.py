"""Input tab: molecule, method and options of a dftgwbse run."""

from __future__ import annotations

import os
import shutil
from pathlib import Path
from typing import Optional

import ase.io
from PySide6 import QtCore, QtGui, QtWidgets

from ..inputs import InputModel, Option
from . import style
from .viewer import MoleculeView

Qt = QtCore.Qt
FUNCTIONALS = [("PBE0", "XC_HYB_GGA_XC_PBEH"),
               ("PBE", "XC_GGA_X_PBE XC_GGA_C_PBE"),
               ("B3LYP", "XC_HYB_GGA_XC_B3LYP"),
               ("BHandHLYP", "XC_HYB_GGA_XC_BHANDHLYP")]
WINDOWS = [("levels up to 3 \u00d7 HOMO (default)", "default"),
           ("all levels", "full"),
           ("set under All options", "")]


class InputTab(QtWidgets.QWidget):
    def __init__(self, model: InputModel, parent=None):
        super().__init__(parent)
        self.model = model
        self.atoms = None
        self.xyz: Optional[Path] = None
        self._loading = False
        self._editors = {}
        self._build()
        self.model.apply_method(tddft=False, gw="G0W0")
        self.model["dftpackage.auxbasisset"] = self._auxiliary(
            self.model["dftpackage.basisset"])
        self.refresh()

    # --- layout -------------------------------------------------------------
    def _build(self) -> None:
        load = QtWidgets.QPushButton("Load molecule\u2026")
        load.clicked.connect(self._ask_molecule)
        self.read_button = QtWidgets.QPushButton("Load options\u2026")
        self.read_button.setToolTip("Start from an existing options file")
        self.read_button.clicked.connect(self._ask_options)
        self.molecule_label = QtWidgets.QLabel("No molecule loaded")
        self.molecule_label.setWordWrap(True)

        self.charge = QtWidgets.QSpinBox()
        self.charge.setRange(-20, 20)
        self.charge.valueChanged.connect(self._charge_changed)
        self.spin = QtWidgets.QSpinBox()
        self.spin.setRange(1, 20)
        self.spin.valueChanged.connect(
            lambda v: self._set("dftpackage.spin", v))
        self.functional = self._combo(FUNCTIONALS, "dftpackage.functional",
                                      editable=True)
        self.functional.setToolTip("Or the libxc names of another functional")
        self.basis = QtWidgets.QComboBox()
        self.basis.setEditable(True)
        self.basis.addItems(self.model.basis_sets())
        self.basis.currentTextChanged.connect(self._basis_changed)
        self.auxiliary = QtWidgets.QComboBox()
        self.auxiliary.setEditable(True)
        self.auxiliary.addItems([""] + self.model.basis_sets(True))
        self.auxiliary.currentTextChanged.connect(
            lambda t: self._set("dftpackage.auxbasisset", t))

        self.tddft = QtWidgets.QCheckBox("TDDFT")
        self.tddft.toggled.connect(self._method_changed)
        self.gw = QtWidgets.QComboBox()
        for text, data in (("no GW", ""), ("G0W0", "G0W0"),
                           ("evGW", "evGW"), ("QSGW", "QSGW")):
            self.gw.addItem(text, data)
        self.gw.currentIndexChanged.connect(self._method_changed)
        self.bse = QtWidgets.QCheckBox("with BSE")
        self.bse.toggled.connect(self._method_changed)
        sigma = self.model.options["gwbse.gw.sigma_integrator"]
        self.sigma = self._combo([(c, c) for c in sigma.choices], sigma.path)
        self.sigma.setToolTip(sigma.help)
        self.window = self._combo(WINDOWS, "gwbse.ranges")
        self.roots = QtWidgets.QSpinBox()
        self.roots.setRange(1, 10000)
        self.roots.valueChanged.connect(self._roots_changed)
        self.tda = QtWidgets.QCheckBox("Tamm\u2013Dancoff approximation")
        self.tda.toggled.connect(self._tda_changed)

        form = QtWidgets.QFormLayout()
        form.setFieldGrowthPolicy(
            QtWidgets.QFormLayout.FieldGrowthPolicy.ExpandingFieldsGrow)
        row = QtWidgets.QHBoxLayout()
        row.addWidget(self.charge, 1)
        row.addWidget(QtWidgets.QLabel("Multiplicity"))
        row.addWidget(self.spin, 1)
        form.addRow("Charge", row)
        form.addRow("Functional", self.functional)
        form.addRow("Basis set", self.basis)
        form.addRow("Auxiliary basis", self.auxiliary)
        form.addRow("Excitations", self.tddft)
        row = QtWidgets.QHBoxLayout()
        row.addWidget(self.gw, 1)
        row.addWidget(self.bse)
        form.addRow("GW", row)
        form.addRow("Self-energy", self.sigma)
        form.addRow("GW/BSE window", self.window)
        form.addRow("Excited states", self.roots)
        form.addRow("", self.tda)
        common = QtWidgets.QWidget()
        box = QtWidgets.QVBoxLayout(common)
        box.addLayout(form)
        box.addStretch(1)

        # all options, from the option files
        self.search = QtWidgets.QLineEdit()
        self.search.setPlaceholderText("Search names and descriptions")
        self.search.setClearButtonEnabled(True)
        self.search.textChanged.connect(self._filter)
        self.changed_only = QtWidgets.QCheckBox("Changed only")
        self.changed_only.toggled.connect(self._filter)
        self.tree = QtWidgets.QTreeWidget()
        self.tree.setHeaderLabels(["Option", "Value"])
        self.tree.setAlternatingRowColors(True)
        self.tree.currentItemChanged.connect(self._show_help)
        self.help = QtWidgets.QTextBrowser()
        self.help.setMaximumHeight(150)
        self._items = {}
        self._add_options(self.model.schema, self.tree.invisibleRootItem())
        self.tree.setColumnWidth(0, 270)
        everything = QtWidgets.QWidget()
        box = QtWidgets.QVBoxLayout(everything)
        row = QtWidgets.QHBoxLayout()
        row.addWidget(self.search, 1)
        row.addWidget(self.changed_only)
        box.addLayout(row)
        box.addWidget(self.tree, 1)
        box.addWidget(self.help)

        self.pages = QtWidgets.QTabWidget()
        self.pages.addTab(common, "Calculation")
        self.pages.addTab(everything, "All options")
        left = QtWidgets.QWidget()
        box = QtWidgets.QVBoxLayout(left)
        box.setContentsMargins(0, 0, 0, 0)
        row = QtWidgets.QHBoxLayout()
        row.addWidget(load, 1)
        row.addWidget(self.read_button, 1)
        box.addLayout(row)
        box.addWidget(self.molecule_label)
        box.addWidget(self.pages, 1)

        self.view = MoleculeView()
        for w in (self.view.fraction, self.view.fraction_label):
            w.hide()
        self.view.layout().itemAt(1).layout().itemAt(0).widget().hide()

        self.preview = QtWidgets.QPlainTextEdit(readOnly=True)
        self.preview.setFont(QtGui.QFontDatabase.systemFont(
            QtGui.QFontDatabase.SystemFont.FixedFont))
        self.problems = QtWidgets.QLabel()
        self.problems.setWordWrap(True)
        self.threads = QtWidgets.QSpinBox()
        self.threads.setRange(1, 1024)
        self.threads.setValue(max(1, (os.cpu_count() or 2) // 2))
        self.threads.valueChanged.connect(self._show_command)
        self.command = QtWidgets.QLineEdit(readOnly=True)
        copy = QtWidgets.QPushButton("Copy")
        copy.clicked.connect(lambda: QtWidgets.QApplication.clipboard()
                             .setText(self.command.text()))
        self.write_button = QtWidgets.QPushButton("Write input\u2026")
        self.write_button.clicked.connect(self._ask_write)
        right = QtWidgets.QWidget()
        box = QtWidgets.QVBoxLayout(right)
        box.setContentsMargins(0, 0, 0, 0)
        box.addWidget(QtWidgets.QLabel("options.xml"))
        box.addWidget(self.preview, 1)
        box.addWidget(self.problems)
        row = QtWidgets.QHBoxLayout()
        row.addWidget(QtWidgets.QLabel("Run with"))
        row.addWidget(self.command, 1)
        row.addWidget(copy)
        box.addLayout(row)
        row = QtWidgets.QHBoxLayout()
        row.addWidget(QtWidgets.QLabel("Threads"))
        row.addWidget(self.threads)
        row.addStretch(1)
        row.addWidget(self.write_button)
        box.addLayout(row)

        main = QtWidgets.QSplitter(Qt.Orientation.Horizontal)
        main.addWidget(left)
        main.addWidget(self.view)
        main.addWidget(right)
        main.setSizes([470, 480, 420])
        layout = QtWidgets.QHBoxLayout(self)
        layout.addWidget(main)

    def _combo(self, items, path: str, editable: bool = False):
        c = QtWidgets.QComboBox()
        for text, data in items:
            c.addItem(text, data)
        if editable:
            c.setEditable(True)
            c.lineEdit().editingFinished.connect(
                lambda: self._combo_changed(c, path))
        c.activated.connect(lambda _: self._combo_changed(c, path))
        return c

    def _combo_changed(self, combo, path: str) -> None:
        i = combo.findText(combo.currentText())
        value = combo.itemData(i) if i >= 0 else combo.currentText()
        if value:
            self._set(path, value)
        elif i >= 0:
            self.pages.setCurrentIndex(1)
            self.search.setText("only needed, if ranges")

    # --- all options --------------------------------------------------------
    def _add_options(self, option: Option, parent) -> None:
        for o in option.children:
            item = QtWidgets.QTreeWidgetItem(parent, [o.name])
            item.setData(0, Qt.ItemDataRole.UserRole, o)
            self._items[o.path] = item
            if o.free:
                item.setText(1, "edit in the file")
                item.setForeground(1, QtGui.QBrush(QtGui.QColor(style.MUTED)))
            elif o.is_section:
                self._add_options(o, item)
            else:
                self._editors[o.path] = self._editor(o)
                self.tree.setItemWidget(item, 1, self._editors[o.path])

    def _editor(self, o: Option):
        if o.kind in ("bool", "choice"):
            w = QtWidgets.QComboBox()
            w.addItems(o.choices if o.default in o.choices
                       else [""] + o.choices)
            w.setFocusPolicy(Qt.FocusPolicy.StrongFocus)
            w.wheelEvent = lambda event: event.ignore()
            w.activated.connect(
                lambda _, p=o.path, w=w: self._set(p, w.currentText()))
        else:
            w = QtWidgets.QLineEdit()
            w.setPlaceholderText("not set")
            w.editingFinished.connect(
                lambda p=o.path, w=w: self._set(p, w.text()))
        return w

    def _filter(self, *_) -> None:
        words = self.search.text().lower().split()
        only = self.changed_only.isChecked()

        def visit(item) -> bool:
            o = item.data(0, Qt.ItemDataRole.UserRole)
            shown = False
            if o is not None and not o.is_section:
                text = f"{o.path} {o.help}".lower()
                shown = (all(w in text for w in words)
                         and not (only and self.model.is_default(o.path)))
            for k in range(item.childCount()):
                shown = visit(item.child(k)) or shown
            item.setHidden(not shown)
            item.setExpanded(shown and bool(words or only))
            return shown

        root = self.tree.invisibleRootItem()
        for k in range(root.childCount()):
            visit(root.child(k))
        if not words and not only:
            for item in self._items.values():
                item.setHidden(False)

    def _show_help(self, item, _=None) -> None:
        o = item.data(0, Qt.ItemDataRole.UserRole) if item else None
        if o is None:
            return
        lines = [f"<b>{o.path}</b>", QtCore.QCoreApplication.translate(
            "", o.help).replace("<", "&lt;")]
        facts = []
        if not o.is_section:
            facts.append(f"Default: {o.default or 'not set'}")
        if o.unit:
            facts.append(f"Unit: {o.unit}")
        if o.choices:
            facts.append("Values: " + ", ".join(o.choices))
        self.help.setHtml("<br>".join(lines) + "<p style='color:"
                          f"{style.MUTED}'>" + "<br>".join(facts) + "</p>")

    # --- changes ------------------------------------------------------------
    def _set(self, path: str, value) -> None:
        if not self._loading:
            self.model[path] = value
            self.refresh()

    def _charge_changed(self, charge: int) -> None:
        if self._loading:
            return
        self.model["dftpackage.charge"] = charge
        self._fit_multiplicity()
        self.refresh()

    def _fit_multiplicity(self) -> None:
        """Lowest multiplicity if the present one does not fit."""
        if self.atoms is None:
            return
        electrons = (sum(self.atoms.numbers)
                     - int(self.model["dftpackage.charge"]))
        if (electrons + int(self.model["dftpackage.spin"])) % 2 == 0:
            self.model["dftpackage.spin"] = 1 + electrons % 2

    def _auxiliary(self, basis: str) -> str:
        name = f"aux-{basis}"
        return name if name in self.model.basis_sets(True) else ""

    def _basis_changed(self, name: str) -> None:
        if self._loading:
            return
        self.model["dftpackage.basisset"] = name
        self.model["dftpackage.auxbasisset"] = self._auxiliary(name)
        self.refresh()

    def _method_changed(self, *_) -> None:
        if self._loading:
            return
        self.model.apply_method(self.tddft.isChecked(),
                                self.gw.currentData(), self.bse.isChecked())
        self._roots_changed(self.roots.value())
        self._tda_changed(self.tda.isChecked())

    def _roots_changed(self, n: int) -> None:
        if not self._loading:
            self.model["gwbse.bse.exctotal"] = n
            self.model["tddft.nroots"] = n
            self.refresh()

    def _tda_changed(self, on: bool) -> None:
        if not self._loading:
            text = "true" if on else "false"
            self.model["gwbse.bse.useTDA"] = text
            self.model["tddft.tda"] = text
            self.refresh()

    def refresh(self) -> None:
        """All widgets from the model."""
        m = self.model
        self._loading = True
        try:
            for w, path in ((self.charge, "dftpackage.charge"),
                            (self.spin, "dftpackage.spin")):
                if m.check_value(path) is None:
                    w.setValue(int(m[path]))
            for c, path in ((self.functional, "dftpackage.functional"),
                            (self.sigma, "gwbse.gw.sigma_integrator"),
                            (self.window, "gwbse.ranges")):
                i = c.findData(m[path])
                if i >= 0:
                    c.setCurrentIndex(i)
                elif c.isEditable():
                    c.setCurrentText(m[path])
                else:
                    c.setCurrentIndex(c.count() - 1)
            for c, path in ((self.basis, "dftpackage.basisset"),
                            (self.auxiliary, "dftpackage.auxbasisset")):
                if c.currentText() != m[path]:
                    c.setCurrentText(m[path])
            self.tddft.setChecked(m.runs_tddft)
            self.gw.setCurrentIndex(max(0, self.gw.findData(m.gw)))
            self.bse.setChecked(m["gwbse.tasks"] != "gw")
            roots = "gwbse.bse.exctotal" if m.gw else "tddft.nroots"
            if m.check_value(roots) is None:
                self.roots.setValue(int(m[roots]))
            self.tda.setChecked(m["gwbse.bse.useTDA" if m.gw
                                  else "tddft.tda"] == "true")
            has_bse = bool(m.gw) and self.bse.isChecked()
            for w in (self.bse, self.sigma, self.window):
                w.setEnabled(bool(m.gw))
            for w in (self.roots, self.tda):
                w.setEnabled(has_bse or m.runs_tddft)
            bold = QtGui.QFont()
            bold.setBold(True)
            for path, w in self._editors.items():
                if isinstance(w, QtWidgets.QComboBox):
                    w.setCurrentText(m[path])
                elif w.text() != m[path]:
                    w.setText(m[path])
                self._items[path].setFont(
                    0, QtGui.QFont() if m.is_default(path) else bold)
        finally:
            self._loading = False
        self.preview.setPlainText(m.to_xml())
        self._show_problems()
        self._show_command()

    def _show_problems(self) -> None:
        symbols = self.atoms.get_chemical_symbols() if self.atoms else None
        found = self.model.check(symbols)
        self._errors = [p for p in found if p.error]
        self.problems.setText("<br>".join(
            f"<span style='color:{'#b3261e' if p.error else style.MUTED}'>"
            f"{p.path}: {p.message}</span>" for p in found))
        self.write_button.setEnabled(self.atoms is not None
                                     and not self._errors)
        self.write_button.setToolTip(
            "Load a molecule first" if self.atoms is None else "")

    def _show_command(self, *_) -> None:
        self.command.setText("xtp_tools -e dftgwbse -o options.xml "
                             f"-t {self.threads.value()} > run.log")

    # --- files --------------------------------------------------------------
    def _ask_molecule(self) -> None:
        name, _ = QtWidgets.QFileDialog.getOpenFileName(
            self, "Load molecule", "", "Structures (*.xyz *.pdb *.mol *.sdf "
            "*.gro *.cif);;All files (*)")
        if name:
            self.load_molecule(name)

    def load_molecule(self, name) -> None:
        try:
            atoms = ase.io.read(str(name))
        except Exception as err:
            QtWidgets.QMessageBox.warning(
                self, "Could not read the molecule", f"{name}\n\n{err}")
            return
        self.atoms, self.xyz = atoms, Path(name)
        self.model["job_name"] = self.xyz.stem.replace(" ", "_")
        self._fit_multiplicity()
        self.molecule_label.setText(
            f"{atoms.get_chemical_formula()}, {len(atoms)} atoms  \u2013  "
            f"{self.xyz.name}")
        self.view.set_molecule(atoms.numbers, atoms.positions)
        self.refresh()

    def _ask_options(self) -> None:
        name, _ = QtWidgets.QFileDialog.getOpenFileName(
            self, "Load options", "", "Options (*.xml);;All files (*)")
        if name:
            self.load_options(name)

    def load_options(self, name) -> None:
        try:
            unknown = self.model.read(name)
        except Exception as err:
            QtWidgets.QMessageBox.warning(self, "Could not read the options",
                                          str(err))
            return
        if self.xyz is not None:
            self.model["job_name"] = self.xyz.stem.replace(" ", "_")
        self.refresh()
        if unknown:
            QtWidgets.QMessageBox.warning(
                self, "Unknown options",
                "This VOTCA version does not know these options, they were "
                "left out:\n\n" + "\n".join(unknown))

    def _ask_write(self) -> None:
        folder = QtWidgets.QFileDialog.getExistingDirectory(
            self, "Folder of the run", str(self.xyz.parent))
        if not folder:
            return
        target = Path(folder) / "options.xml"
        geometry = Path(folder) / f"{self.model['job_name']}.xyz"
        old = [p.name for p in (target, geometry)
               if p.exists() and not (p == geometry and self.xyz.exists()
                                      and p.samefile(self.xyz))]
        if old and QtWidgets.QMessageBox.question(
                self, "Overwrite?", f"{' and '.join(old)} already exist"
                f"{'s' if len(old) == 1 else ''} in this folder. Overwrite?"
                ) != QtWidgets.QMessageBox.StandardButton.Yes:
            return
        self.write_to(folder)

    def write_to(self, folder) -> None:
        """options.xml and <job_name>.xyz in the folder."""
        folder = Path(folder)
        self.model.write(folder / "options.xml")
        geometry = folder / f"{self.model['job_name']}.xyz"
        if self.xyz.suffix.lower() == ".xyz":
            if not (geometry.exists() and geometry.samefile(self.xyz)):
                shutil.copyfile(self.xyz, geometry)
        else:
            self.atoms.set_pbc(False)
            ase.io.write(str(geometry), self.atoms, format="xyz")
        self.view.message.setText(f"Written: {folder / 'options.xml'}")

    def shutdown(self) -> None:
        self.view.close_view()
