"""Results tab: orb files, excitations, levels, comparison."""

from __future__ import annotations

import csv
from pathlib import Path
from typing import List, Optional

import numpy as np
from matplotlib.backends.backend_qtagg import FigureCanvasQTAgg
from matplotlib.figure import Figure
from PySide6 import QtCore, QtGui, QtWidgets

from ..results import Grid, OrbFile, evaluate, pair_states
from . import style
from .viewer import MoleculeView, Panel

Qt = QtCore.Qt
SHOW = ["Natural transition orbitals", "Difference density",
        "Hole and electron density"]


class _Signals(QtCore.QObject):
    done = QtCore.Signal(int, object, str)


class _Job(QtCore.QRunnable):
    """Function run in a worker thread; the ticket identifies its request."""

    def __init__(self, ticket: int, function):
        super().__init__()
        self.ticket, self.function = ticket, function
        self.signals = _Signals()

    def run(self) -> None:
        result, error = None, ""
        try:
            result = self.function()
        except Exception as err:   # shown in the window
            error = f"{type(err).__name__}: {err}"
        self.signals.done.emit(self.ticket, result, error)


def _table(headers: List[str]) -> QtWidgets.QTableWidget:
    t = QtWidgets.QTableWidget(0, len(headers))
    t.setHorizontalHeaderLabels(headers)
    t.verticalHeader().hide()
    t.verticalHeader().setDefaultSectionSize(24)
    t.setSelectionBehavior(
        QtWidgets.QAbstractItemView.SelectionBehavior.SelectRows)
    t.setSelectionMode(
        QtWidgets.QAbstractItemView.SelectionMode.SingleSelection)
    t.setEditTriggers(QtWidgets.QAbstractItemView.EditTrigger.NoEditTriggers)
    t.setShowGrid(False)
    t.setAlternatingRowColors(True)
    t.horizontalHeader().setHighlightSections(False)
    t.horizontalHeader().setStretchLastSection(True)
    return t


def _fill(table: QtWidgets.QTableWidget, rows, left=()) -> None:
    """Text cells; numbers right-aligned except in the columns left."""
    table.blockSignals(True)
    table.clearSelection()
    table.setCurrentCell(-1, -1)
    table.setRowCount(len(rows))
    for i, row in enumerate(rows):
        for j, text in enumerate(row):
            item = QtWidgets.QTableWidgetItem(text)
            side = (Qt.AlignmentFlag.AlignLeft if j in left
                    else Qt.AlignmentFlag.AlignRight)
            item.setTextAlignment(side | Qt.AlignmentFlag.AlignVCenter)
            table.setItem(i, j, item)
    table.resizeColumnsToContents()
    # the last column fills the table again
    table.horizontalHeader().setStretchLastSection(False)
    table.horizontalHeader().setStretchLastSection(True)
    table.blockSignals(False)


class Entry:
    """A loaded file and its colour."""

    def __init__(self, orb: OrbFile, name: str, color: str):
        self.orb, self.name, self.color = orb, name, color
        # the excitations looked at; those of a TDDFT run if there are any,
        # as the file may also hold the GW-BSE states of an earlier run
        kinds = list(orb.states)
        self.kind = next((k for k in kinds if k.startswith("tddft")),
                         kinds[0] if kinds else "")


class ResultsTab(QtWidgets.QWidget):
    status = QtCore.Signal(str)

    def __init__(self, parent=None):
        super().__init__(parent)
        self.entries: List[Entry] = []
        self._ticket = 0
        self._jobs = {}
        self._pool = QtCore.QThreadPool(self)
        self._pool.setMaxThreadCount(1)
        self._build()
        self._update_enabled()

    # --- layout -------------------------------------------------------------
    def _build(self) -> None:
        self.files = QtWidgets.QListWidget()
        self.files.currentRowChanged.connect(self._file_changed)
        self.info = QtWidgets.QLabel()
        self.info.setWordWrap(True)
        self.info.setTextInteractionFlags(
            Qt.TextInteractionFlag.TextSelectableByMouse)
        self.info.setAlignment(Qt.AlignmentFlag.AlignTop)
        open_button = QtWidgets.QPushButton("Open orb files\u2026")
        open_button.clicked.connect(self.ask_files)
        self.close_button = QtWidgets.QPushButton("Close file")
        self.close_button.clicked.connect(self._close_file)
        self.spin_density = QtWidgets.QPushButton("Show spin density")
        self.spin_density.clicked.connect(self._show_spin_density)
        left = QtWidgets.QWidget()
        box = QtWidgets.QVBoxLayout(left)
        box.setContentsMargins(0, 0, 0, 0)
        row = QtWidgets.QHBoxLayout()
        row.addWidget(open_button, 1)
        row.addWidget(self.close_button)
        box.addLayout(row)
        box.addWidget(self.files, 1)
        box.addWidget(self.info, 2)
        box.addWidget(self.spin_density)

        self.view = MoleculeView()

        # excitations
        self.kind = QtWidgets.QComboBox()
        self.kind.currentIndexChanged.connect(self._kind_changed)
        self.show_what = QtWidgets.QComboBox()
        self.show_what.addItems(SHOW)
        self.show_what.currentIndexChanged.connect(self._show_state)
        self.state_table = _table(["#", "Energy (eV)", "f", "\u27e8S\u00b2\u27e9",
                                   "Sym.", "Main transition"])
        self.state_table.itemSelectionChanged.connect(self._state_selected)
        self.detail_table = _table(["Weight", "Transition"])
        self.detail_table.itemSelectionChanged.connect(self._detail_selected)
        self.nto_table = _table(["Weight", "Spin"])
        self.nto_table.itemSelectionChanged.connect(self._show_state)
        self.width = QtWidgets.QDoubleSpinBox()
        self.width.setRange(0.01, 2.0)
        self.width.setSingleStep(0.05)
        self.width.setValue(0.20)
        self.width.setSuffix(" eV")
        self.width.valueChanged.connect(self._draw_spectrum)
        self.spectrum = FigureCanvasQTAgg(Figure(layout="constrained", dpi=96))
        self.spectrum.setMinimumHeight(170)
        excitations = QtWidgets.QWidget()
        box = QtWidgets.QVBoxLayout(excitations)
        row = QtWidgets.QHBoxLayout()
        row.addWidget(self.kind, 1)
        row.addWidget(QtWidgets.QLabel("Show"))
        row.addWidget(self.show_what, 1)
        box.addLayout(row)
        split = QtWidgets.QSplitter(Qt.Orientation.Vertical)
        split.addWidget(self.state_table)
        details = QtWidgets.QSplitter(Qt.Orientation.Horizontal)
        for title, table in (("Transitions of the state", self.detail_table),
                             ("Its NTO pairs", self.nto_table)):
            w = QtWidgets.QWidget()
            v = QtWidgets.QVBoxLayout(w)
            v.setContentsMargins(0, 4, 0, 0)
            v.addWidget(QtWidgets.QLabel(title))
            v.addWidget(table)
            details.addWidget(w)
        details.setSizes([300, 160])
        split.addWidget(details)
        w = QtWidgets.QWidget()
        v = QtWidgets.QVBoxLayout(w)
        v.setContentsMargins(0, 4, 0, 0)
        row = QtWidgets.QHBoxLayout()
        row.addWidget(QtWidgets.QLabel("Spectrum, all open files"), 1)
        row.addWidget(QtWidgets.QLabel("Width (FWHM)"))
        row.addWidget(self.width)
        v.addLayout(row)
        v.addWidget(self.spectrum, 1)
        split.addWidget(w)
        split.setSizes([330, 150, 230])
        box.addWidget(split)

        # levels
        self.level_kind = QtWidgets.QComboBox()
        self.level_kind.addItems(["Kohn\u2013Sham orbitals",
                                  "QSGW orbitals"])
        self.level_kind.currentIndexChanged.connect(self._show_level)
        self.level_table = _table(["Level", "Occ.", "Sym.", "KS (eV)",
                                   "QP (eV)", "QP \u2212 KS"])
        self.level_table.itemSelectionChanged.connect(self._level_selected)
        self.diagram = FigureCanvasQTAgg(Figure(layout="constrained", dpi=96))
        self.diagram.setMinimumHeight(220)
        self.diagram.mpl_connect("button_press_event", self._diagram_clicked)
        self.diagram.setToolTip("Click a level to see its orbital")
        levels = QtWidgets.QWidget()
        box = QtWidgets.QVBoxLayout(levels)
        row = QtWidgets.QHBoxLayout()
        row.addWidget(QtWidgets.QLabel("Show"))
        row.addWidget(self.level_kind, 1)
        box.addLayout(row)
        split = QtWidgets.QSplitter(Qt.Orientation.Vertical)
        split.addWidget(self.diagram)
        split.addWidget(self.level_table)
        split.setSizes([330, 330])
        box.addWidget(split)

        # comparison
        self.reference = QtWidgets.QComboBox()
        self.reference.currentIndexChanged.connect(self._compare)
        self.compare_table = _table([""])
        self.compare_table.cellClicked.connect(self._compare_clicked)
        self.compare_note = QtWidgets.QLabel()
        self.compare_note.setWordWrap(True)
        self.compare_note.setStyleSheet(f"color:{style.MUTED};")
        compare = QtWidgets.QWidget()
        box = QtWidgets.QVBoxLayout(compare)
        row = QtWidgets.QHBoxLayout()
        row.addWidget(QtWidgets.QLabel("Reference"))
        row.addWidget(self.reference, 1)
        box.addLayout(row)
        box.addWidget(self.compare_table, 1)
        box.addWidget(self.compare_note)

        self.tabs = QtWidgets.QTabWidget()
        self.tabs.addTab(excitations, "Excitations")
        self.tabs.addTab(levels, "Levels")
        self.tabs.addTab(compare, "Compare")
        self.tabs.currentChanged.connect(
            lambda i: self._compare() if i == 2 else None)

        main = QtWidgets.QSplitter(Qt.Orientation.Horizontal)
        main.addWidget(left)
        main.addWidget(self.view)
        main.addWidget(self.tabs)
        main.setSizes([230, 620, 520])
        main.setStretchFactor(1, 1)
        layout = QtWidgets.QHBoxLayout(self)
        layout.addWidget(main)

    # --- files --------------------------------------------------------------
    @property
    def entry(self) -> Optional[Entry]:
        i = self.files.currentRow()
        return self.entries[i] if 0 <= i < len(self.entries) else None

    @property
    def states(self):
        e, name = self.entry, self.kind.currentData()
        return e.orb.states.get(name) if e and name else None

    def ask_files(self) -> None:
        names, _ = QtWidgets.QFileDialog.getOpenFileNames(
            self, "Open orb files", "", "VOTCA orbitals (*.orb);;All files (*)")
        self.open_files(names)

    def open_files(self, names) -> None:
        errors, first = [], len(self.entries)
        for name in names:
            path = Path(name).resolve()
            if any(e.orb.path == path for e in self.entries):
                continue
            try:
                orb = OrbFile(path)
            except Exception as err:
                errors.append(f"{name}: {err}")
                continue
            used = [e.color for e in self.entries]
            color = min(style.SERIES, key=used.count)
            self.entries.append(Entry(orb, "", color))
        self._name_entries()
        self._list_files(first if len(self.entries) > first
                         else self.files.currentRow())
        if errors:
            QtWidgets.QMessageBox.warning(self, "Could not open",
                                          "\n\n".join(errors))

    def _name_entries(self) -> None:
        """Shortest names (file, folder/file, ...) that differ."""
        paths = [e.orb.path for e in self.entries]
        for e in self.entries:
            for depth in range(1, len(e.orb.path.parts)):
                name = "/".join(e.orb.path.parts[-depth:])
                if sum("/".join(p.parts[-depth:]) == name
                       for p in paths) == 1:
                    break
            e.name = name

    def _list_files(self, row: int) -> None:
        self.files.blockSignals(True)
        self.files.clear()
        for e in self.entries:
            pix = QtGui.QPixmap(12, 12)
            pix.fill(QtGui.QColor(e.color))
            item = QtWidgets.QListWidgetItem(QtGui.QIcon(pix), e.name)
            item.setToolTip(str(e.orb.path))
            self.files.addItem(item)
        self.files.setCurrentRow(min(row, len(self.entries) - 1))
        self.files.blockSignals(False)
        self._file_changed()

    def _close_file(self) -> None:
        row = self.files.currentRow()
        if row >= 0:
            del self.entries[row]
            self._name_entries()
            self._list_files(max(0, row - 1))

    def _update_enabled(self) -> None:
        e = self.entry
        self.tabs.setEnabled(e is not None)
        self.close_button.setEnabled(e is not None)
        self.spin_density.setEnabled(bool(e and e.orb.unrestricted))
        if e is None:
            self.info.setText("Open the orb file of a dftgwbse run. Several "
                              "files can be open at once to compare methods.")

    def _file_changed(self, *_) -> None:
        self._update_enabled()
        self._cancel()
        self.kind.blockSignals(True)
        self.kind.clear()
        e = self.entry
        if e is not None:
            for name, s in e.orb.states.items():
                self.kind.addItem(s.title, name)
            i = max(0, self.kind.findData(e.kind))
            self.kind.setCurrentIndex(i)
        self.kind.blockSignals(False)
        self._fill_reference()
        if e is None:
            self.view.set_molecule([], np.zeros((0, 3)))
            for t in (self.state_table, self.level_table, self.detail_table,
                      self.nto_table):
                _fill(t, [])
            self._draw_spectrum()
            self._draw_diagram()
            return
        self.view.set_molecule(e.orb.numbers, e.orb.positions_angstrom)
        self._show_info()
        self._fill_levels()
        self._kind_changed()

    def _show_info(self) -> None:
        o = self.entry.orb
        a = o.attributes
        rows = [("Molecule", o.formula),
                ("Charge, mult.", f"{a.get('charge', 0)}, {a.get('spin', 1)}"),
                ("Functional", o.functional.replace("_", "_\u200b")),
                ("Basis", f"{o.basis.name} ({o.basis.size})"),
                ("GW", o.gw_method or "none"),
                ("E(DFT)", f"{o.total_energy:.6f} Ha")]
        if o.point_group:
            rows.append(("Point group", o.point_group))
        if o.unrestricted:
            rows.append(("\u27e8S\u00b2\u27e9 ref.", f"{o.reference_s2:.4f}"))
        gaps = []
        for spin in o.spins:
            n = o.occupied(spin)
            e = o.gw_energies(spin)
            i = n - o.qpmin
            if e is not None and 0 < i < len(e):
                gaps.append(f"{e[i] - e[i - 1]:.2f}")
        if gaps:
            rows.append(("QP gap", " / ".join(gaps) + " eV"))
        self.info.setText(
            "<table cellpadding=2>" + "".join(
                f"<tr><td style='color:{style.MUTED}'>{k}</td><td>{v}</td>"
                "</tr>" for k, v in rows) + "</table>")

    # --- excitations --------------------------------------------------------
    def _kind_changed(self, *_) -> None:
        s = self.states
        if s is not None:
            self.entry.kind = s.name
        _fill(self.detail_table, [])
        _fill(self.nto_table, [])
        rows = []
        if s is not None:
            f, s2 = s.oscillator_strengths, s.s2
            for i in range(len(s)):
                main = s.transitions(i, 0.05)[:1]
                rows.append([
                    str(i + 1), f"{s.energies[i]:.3f}",
                    f"{f[i]:.4f}" if f is not None else "",
                    f"{s2[i]:.2f}" if s2 is not None else "",
                    s.symmetry[i],
                    f"{main[0].label}  ({100 * main[0].weight:.0f} %)"
                    if main else "mixed"])
        _fill(self.state_table, rows, left=(4, 5))
        self.state_table.setColumnHidden(3, s is None or s.s2 is None)
        self.state_table.setColumnHidden(4, s is None or not any(s.symmetry))
        self._draw_spectrum()

    @property
    def state(self) -> int:
        return self.state_table.currentRow()

    def select_state(self, i: int) -> None:
        if self.state_table.selectedItems() and self.state == i:
            self._state_selected()    # show it again, e.g. after a level
        else:
            self.state_table.selectRow(i)

    def _state_selected(self) -> None:
        s, i = self.states, self.state
        if s is None or i < 0 or not self.state_table.selectedItems():
            return
        self._transitions = s.transitions(i)
        _fill(self.detail_table, [[f"{100 * t.weight:.0f} %", t.label]
                                  for t in self._transitions], left=(1,))
        self._ntos = s.ntos(i)
        _fill(self.nto_table, [[f"{100 * n.weight:.0f} %",
                                n.spin if self.entry.orb.unrestricted
                                else "both"] for n in self._ntos], left=(1,))
        self._draw_spectrum()
        self._show_state()

    def _show_state(self, *_) -> None:
        s, i = self.states, self.state
        if s is None or i < 0 or not self.state_table.selectedItems():
            return
        orb = self.entry.orb
        name = f"State {i + 1}, {s.energies[i]:.2f} eV"
        what = self.show_what.currentIndex()
        if what == 0:
            k = self.nto_table.currentRow() \
                if self.nto_table.selectedItems() else 0
            nto = self._ntos[k]
            part = f"{100 * nto.weight:.0f} %" + (
                f", {nto.spin}" if orb.unrestricted else "")
            self._request(orb, lambda: [
                ("orbitals", np.stack([nto.hole, nto.particle], axis=1),
                 [f"{name}: hole ({part})", "electron"])])
        elif what == 1:
            self._request(orb, lambda: [
                ("density", *s.density_orbitals(i),
                 f"{name}: difference density\nblue gain, orange loss")])
        else:
            self._request(orb, lambda: [
                ("density", *s.density_orbitals(i, "hole"),
                 f"{name}: hole density"),
                ("density", *s.density_orbitals(i, "electron"),
                 "electron density")])

    def _detail_selected(self) -> None:
        """The two orbitals of a transition."""
        row = self.detail_table.currentRow()
        if row < 0 or not self.detail_table.selectedItems():
            return
        t, s, orb = self._transitions[row], self.states, self.entry.orb
        C = orb.orbitals(t.spin, s.kind)[:, [t.occupied, t.virtual]]
        self._request(orb, lambda: [
            ("orbitals", C, [orb.level_name(t.occupied, t.spin),
                             orb.level_name(t.virtual, t.spin)])])

    def _draw_spectrum(self, *_) -> None:
        fig = self.spectrum.figure
        fig.clear()
        ax = fig.add_subplot()
        style.clean_axes(ax)
        drawn = []
        for e in self.entries:
            # of each file the excitations last looked at
            s = e.orb.states.get(e.kind)
            if s is not None and s.oscillator_strengths is not None:
                drawn.append((e, s, np.nan_to_num(s.oscillator_strengths)))
        if not drawn:
            ax.text(0.5, 0.5, "no oscillator strengths", ha="center",
                    va="center", color=style.MUTED, transform=ax.transAxes)
            ax.set_axis_off()
            self.spectrum.draw_idle()
            return
        sigma = self.width.value() / 2.3548
        high = max(s.energies.max() for _, s, _ in drawn)
        low = min(s.energies.min() for _, s, _ in drawn)
        x = np.linspace(max(0, low - 0.5), high + 0.5, 1200)
        titles = [s.title for _, s, _ in drawn]
        for e, s, f in drawn:
            current = e is self.entry
            y = (f[:, None] * np.exp(
                -0.5 * ((x - s.energies[:, None]) / sigma) ** 2)).sum(axis=0)
            ax.plot(x, y, color=e.color, lw=2 if current else 1.2,
                    alpha=1 if current else 0.7,
                    label=s.title + (f"  {e.name}" if titles.count(s.title)
                                     > 1 else ""))
            if current:
                ax.vlines(s.energies, 0, f, color=e.color, lw=1.2)
                if self.state >= 0 and self.state_table.selectedItems():
                    ax.axvline(s.energies[self.state], color=style.INK,
                               lw=0.9, ls=":")
        ax.set_ylim(bottom=0)
        ax.set_xlim(x[0], x[-1])
        ax.set_xlabel("Energy (eV)")
        ax.set_ylabel("Oscillator strength")
        if len(drawn) > 1:
            ax.legend(frameon=False, fontsize=8, labelcolor=style.INK)
        self.spectrum.draw_idle()

    # --- levels -------------------------------------------------------------
    def _fill_levels(self) -> None:
        o = self.entry.orb
        self._levels = []
        rows = []
        for spin in o.spins:
            n, qp = o.occupied(spin), o.gw_energies(spin)
            last = min(len(o.ks[spin]), n + 20)
            if qp is not None:
                last = max(last, min(o.qpmin + len(qp), n + 60))
            for i in range(last - 1, -1, -1):
                e = None
                if qp is not None and 0 <= i - o.qpmin < len(qp):
                    e = qp[i - o.qpmin]
                ks = o.ks[spin][i]
                self._levels.append((spin, i, ks, e))
                rows.append([
                    f"{i}  {o.level_name(i, spin)}",
                    ("1" if o.unrestricted else "2") if i < n else "0",
                    o.level_symmetry.get(spin, {}).get(i, ""), f"{ks:.3f}",
                    f"{e:.3f}" if e is not None else "",
                    f"{e - ks:+.3f}" if e is not None else ""])
        _fill(self.level_table, rows, left=(0, 2))
        self.level_table.setColumnHidden(2, not o.level_symmetry)
        self.level_kind.setEnabled(o.is_qsgw)
        self.level_kind.blockSignals(True)
        self.level_kind.setCurrentIndex(1 if o.is_qsgw else 0)
        self.level_kind.blockSignals(False)
        homo = next(k for k, l in enumerate(self._levels)
                    if l[1] == o.occupied(l[0]) - 1)
        self.level_table.scrollToItem(
            self.level_table.item(homo, 0),
            QtWidgets.QAbstractItemView.ScrollHint.PositionAtCenter)
        self._draw_diagram()

    def _level_selected(self) -> None:
        if self.level_table.selectedItems():
            self._draw_diagram()
            self._show_level()

    def _show_level(self, *_) -> None:
        row = self.level_table.currentRow()
        if row < 0 or not self.level_table.selectedItems():
            return
        spin, i, ks, qp = self._levels[row]
        orb = self.entry.orb
        rotated = orb.is_qsgw and self.level_kind.currentIndex() == 1
        energy = qp if rotated and qp is not None else ks
        C = orb.orbitals(spin, "gw" if rotated else "ks")[:, [i]]
        label = (f"{orb.level_name(i, spin)}, "
                 f"{'QSGW' if rotated else 'KS'} {energy:.2f} eV")
        self._request(orb, lambda: [("orbitals", C, [label])])

    def _draw_diagram(self) -> None:
        fig = self.diagram.figure
        fig.clear()
        self._marks = []
        e = self.entry
        if e is None:
            self.diagram.draw_idle()
            return
        o = e.orb
        ax = fig.add_subplot()
        style.clean_axes(ax)
        row = self.level_table.currentRow() \
            if self.level_table.selectedItems() else -1
        ticks, frontier = [], []
        for c, spin in enumerate(o.spins):
            for k, what in enumerate(("KS", "QP")):
                if what == "QP" and o.gw_energies(spin) is None:
                    continue
                x = c * 2.4 + k
                ticks.append((x, what + (
                    f" {'\u03b1' if spin == 'alpha' else '\u03b2'}"
                    if o.unrestricted else "")))
                n = o.occupied(spin)
                for r, (s, i, ks, qp) in enumerate(self._levels):
                    energy = ks if what == "KS" else qp
                    if s != spin or energy is None:
                        continue
                    if i in (n - 1, n):
                        frontier.append(energy)
                    ax.hlines(energy, x - 0.38, x + 0.38,
                              color=style.POSITIVE if i < n
                              else style.NEGATIVE,
                              lw=3.2 if r == row else 1.4)
                    self._marks.append((x, energy, r))
        ax.set_xticks([t[0] for t in ticks], [t[1] for t in ticks])
        ax.set_ylim(min(frontier) - 6, max(frontier) + 4)
        ax.axhline(0, color=style.GRID, lw=1, zorder=0)
        ax.set_ylabel("Energy (eV)")
        ax.set_title("blue occupied, orange unoccupied", fontsize=8,
                     color=style.MUTED, loc="left")
        self.diagram.draw_idle()

    def _diagram_clicked(self, event) -> None:
        if event.inaxes is None or not self._marks:
            return
        near = [(abs(y - event.ydata), r) for x, y, r in self._marks
                if abs(x - event.xdata) < 0.5]
        if near:
            r = min(near)[1]
            self.level_table.selectRow(r)
            self.level_table.scrollToItem(self.level_table.item(r, 0))

    # --- comparison ---------------------------------------------------------
    def _sets(self):
        return [(e, s) for e in self.entries for s in e.orb.states.values()]

    def _fill_reference(self) -> None:
        old = self.reference.currentText()
        self.reference.blockSignals(True)
        self.reference.clear()
        for e, s in self._sets():
            self.reference.addItem(f"{s.title}  \u2013  {e.name}")
        self.reference.setCurrentIndex(max(0, self.reference.findText(old)))
        self.reference.blockSignals(False)
        if self.tabs.currentIndex() == 2:
            self._compare()

    def _compare(self, *_) -> None:
        sets = self._sets()
        i = self.reference.currentIndex()
        if not (0 <= i < len(sets)):
            self.compare_table.setRowCount(0)
            return
        ref_entry, ref = sets[i]
        others, notes = [], []
        QtWidgets.QApplication.setOverrideCursor(Qt.CursorShape.WaitCursor)
        try:
            for e, s in sets:
                if s is ref:
                    continue
                try:
                    others.append((e, s, pair_states(ref, s)))
                except ValueError as err:
                    notes.append(f"{e.name}: {err}.")
        finally:
            QtWidgets.QApplication.restoreOverrideCursor()
        self._columns = [(ref_entry, ref, None)] + others
        titles = [s.title for _, s, _ in self._columns]
        head = ["#", "Sym.", f"{ref.title} (eV)"]
        for e, s, _ in others:
            name = s.title if titles.count(s.title) == 1 \
                else f"{s.title}\n{e.name}"
            head += [name, "\u0394", "Overlap"]
        self.compare_table.setColumnCount(len(head))
        self.compare_table.setHorizontalHeaderLabels(head)
        rows = []
        for k in range(len(ref)):
            row = [str(k + 1), ref.symmetry[k], f"{ref.energies[k]:.3f}"]
            for _, s, pairs in others:
                p = pairs[k]
                if p.second is None:
                    row += ["\u2013", "", f"{p.overlap:.2f}"]
                else:
                    d = s.energies[p.second] - ref.energies[k]
                    row += [f"{s.energies[p.second]:.3f}", f"{d:+.3f}",
                            f"{p.overlap:.2f}"]
            rows.append(row)
        _fill(self.compare_table, rows, left=(1,))
        text = ("States are paired by the overlap of their amplitudes, not "
                "by energy. \u2013: no counterpart with an overlap of at "
                "least 0.5; it may lie above the computed roots. Click an "
                "energy to show the state.")
        if not others and not notes:
            text = "Open a second file to compare its states with these."
        self.compare_note.setText(" ".join([text] + notes))

    def _compare_clicked(self, row: int, column: int) -> None:
        k = 0 if column < 3 else (column - 3) // 3 + 1
        entry, states, pairs = self._columns[k]
        i = row if pairs is None else pairs[row].second
        if i is None:
            return
        if entry is not self.entry:
            # keep the comparison: only the file and the state change
            self.files.setCurrentRow(self.entries.index(entry))
        self.kind.setCurrentIndex(self.kind.findData(states.name))
        self.select_state(i)

    # --- fields in the 3D view ----------------------------------------------
    def _show_spin_density(self) -> None:
        orb = self.entry.orb
        self._request(orb, lambda: [
            ("density", *orb.spin_density_orbitals(),
             "Spin density (DFT)\nblue: alpha, orange: beta")])

    def _cancel(self) -> None:
        self._ticket += 1

    def _request(self, orb: OrbFile, fields) -> None:
        """Evaluate fields in the background; only the last request is
        shown."""
        self._cancel()
        self.view.message.setText("computing\u2026")

        def work():
            jobs = fields()
            # large box for diffuse states: until the orbitals are inside
            for padding in (7.0, 11.0, 16.0):
                grid = Grid.around(orb.positions, padding, 0.22, 900_000)
                panels, inside = [], 1.0
                for kind, C, *rest in jobs:
                    if kind == "orbitals":
                        psi = evaluate(orb.basis, C, grid)
                        norm = (psi ** 2).sum(axis=(1, 2, 3)) \
                            * grid.volume_element
                        inside = min(inside, norm.min())
                        panels += [Panel(p, grid, t, True)
                                   for p, t in zip(psi, rest[0])]
                    else:
                        w, title = rest
                        rho = evaluate(orb.basis, C, grid, w)
                        # exact for one sign, a lower bound otherwise
                        if (w >= 0).all():
                            inside = min(inside, rho.sum()
                                         * grid.volume_element / w.sum())
                        panels.append(Panel(rho, grid, title, False))
                if inside > 0.985:
                    break
            return panels

        job = _Job(self._ticket, work)
        job.setAutoDelete(False)
        self._jobs[self._ticket] = job
        job.signals.done.connect(self._finished)
        self._pool.start(job)

    @QtCore.Slot(int, object, str)
    def _finished(self, ticket: int, panels, error: str) -> None:
        self._jobs.pop(ticket, None)
        if ticket != self._ticket:
            return
        if error:
            self.view.clear_surfaces(error)
        else:
            self.view.show_panels(panels)

    @property
    def busy(self) -> bool:
        return bool(self._jobs)

    # --- export -------------------------------------------------------------
    def export_table(self, filename: str) -> None:
        """The table of the current tab as csv."""
        table = [self.state_table, self.level_table,
                 self.compare_table][self.tabs.currentIndex()]
        columns = [c for c in range(table.columnCount())
                   if not table.isColumnHidden(c)]
        with open(filename, "w", newline="", encoding="utf-8") as f:
            out = csv.writer(f)
            out.writerow([table.horizontalHeaderItem(c).text()
                          .replace("\n", " ") for c in columns])
            for r in range(table.rowCount()):
                out.writerow([table.item(r, c).text() for c in columns])

    def shutdown(self) -> None:
        self._cancel()
        self._pool.waitForDone(10000)
        self.view.close_view()
