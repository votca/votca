"""Main window and start-up."""

from __future__ import annotations

import os
import sys
from pathlib import Path

os.environ.setdefault("QT_API", "pyside6")

from PySide6 import QtGui, QtWidgets  # noqa: E402

from ..inputs import InputModel  # noqa: E402
from .input_tab import InputTab  # noqa: E402
from .results_tab import ResultsTab  # noqa: E402


class MainWindow(QtWidgets.QMainWindow):
    def __init__(self):
        super().__init__()
        self.setWindowTitle("VOTCA-XTP")
        self.setAcceptDrops(True)
        self.results = ResultsTab()
        self.tabs = QtWidgets.QTabWidget()
        self.tabs.setDocumentMode(True)
        self.tabs.addTab(self.results, "Results")
        self.input = None
        try:
            self.input = InputTab(InputModel())
            self.tabs.addTab(self.input, "Input")
        except FileNotFoundError as err:
            # results can be viewed without a VOTCA installation
            label = QtWidgets.QLabel(str(err))
            label.setMargin(24)
            self.tabs.addTab(label, "Input")
        self.setCentralWidget(self.tabs)
        self._menus()
        self.resize(1440, 900)

    def _menus(self) -> None:
        Key = QtGui.QKeySequence
        menu = self.menuBar().addMenu("File")

        def action(text, slot, key=None):
            a = menu.addAction(text)
            a.triggered.connect(lambda _=False: slot())
            if key:
                a.setShortcut(Key(key))

        action("Open orb files\u2026", self._open, "Ctrl+O")
        menu.addSeparator()
        action("Save image\u2026", self._save_image, "Ctrl+S")
        action("Save cube files\u2026", self._save_cubes)
        action("Save table as csv\u2026", self._save_table)
        menu.addSeparator()
        action("Quit", self.close, "Ctrl+Q")

    def _open(self) -> None:
        self.tabs.setCurrentWidget(self.results)
        self.results.ask_files()

    def _ask_name(self, title: str, suffix: str) -> str:
        name, _ = QtWidgets.QFileDialog.getSaveFileName(
            self, title, "", f"*{suffix}")
        if name and not name.endswith(suffix):
            name += suffix
        return name

    def _save_image(self) -> None:
        tab = self.input if self.tabs.currentIndex() == 1 else self.results
        if tab and (name := self._ask_name("Save image", ".png")):
            tab.view.save_image(name)

    def _save_cubes(self) -> None:
        if not self.results.view.panels:
            QtWidgets.QMessageBox.information(
                self, "Nothing to save", "Select a state or a level first.")
        elif name := self._ask_name("Save cube file", ".cube"):
            self.results.view.save_cubes(name)

    def _save_table(self) -> None:
        if self.results.entry and (
                name := self._ask_name("Save table", ".csv")):
            self.results.export_table(name)

    def open_paths(self, paths) -> None:
        """orb files to the results, structures and options to the input."""
        orbs = [p for p in paths if str(p).endswith(".orb")]
        rest = [p for p in paths if p not in orbs]
        if orbs:
            self.results.open_files(orbs)
            self.tabs.setCurrentWidget(self.results)
        for p in rest:
            if self.input is None:
                break
            if str(p).endswith(".xml"):
                self.input.load_options(p)
            else:
                self.input.load_molecule(p)
            self.tabs.setCurrentWidget(self.input)

    def dragEnterEvent(self, event) -> None:
        if event.mimeData().hasUrls():
            event.acceptProposedAction()

    def dropEvent(self, event) -> None:
        self.open_paths([u.toLocalFile() for u in event.mimeData().urls()])

    def closeEvent(self, event) -> None:
        self.results.shutdown()
        if self.input is not None:
            self.input.shutdown()
        super().closeEvent(event)


def main(paths=()) -> int:
    missing = [str(p) for p in paths if not Path(p).is_file()]
    if missing:
        sys.exit("no such file: " + ", ".join(missing))
    app = QtWidgets.QApplication.instance() or QtWidgets.QApplication(
        sys.argv[:1])
    app.setApplicationName("VOTCA-XTP")
    window = MainWindow()
    window.show()
    window.open_paths(list(paths))
    return app.exec()
