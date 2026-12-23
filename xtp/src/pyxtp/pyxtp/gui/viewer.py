"""3D view: molecule and isosurfaces in one or two linked panels."""

from __future__ import annotations

import numpy as np
import pyvista as pv
from ase.data import covalent_radii
from ase.data.colors import jmol_colors
from PySide6 import QtCore, QtWidgets
from pyvistaqt import QtInteractor

from ..results.grid import isovalue, write_cube
from ..utils import BOHR2ANG
from . import style


def bonds(numbers, positions):
    """Pairs of atoms closer than 1.2 times the sum of the radii (Angstrom)."""
    r = covalent_radii[np.asarray(numbers)]
    d = np.linalg.norm(positions[:, None] - positions[None], axis=2)
    i, j = np.nonzero(np.triu(d < 1.2 * (r[:, None] + r[None]), 1))
    return list(zip(i.tolist(), j.tolist()))


class Panel:
    """One field shown: values on a grid and how to draw them."""

    def __init__(self, values, grid, title: str, squared: bool):
        self.values, self.grid = values, grid
        self.title, self.squared = title, squared


class MoleculeView(QtWidgets.QWidget):
    """The plotter with its controls. Positions in Angstrom."""

    def __init__(self, parent=None):
        super().__init__(parent)
        self.plotter = QtInteractor(self, shape=(1, 2), border=False,
                                    auto_update=False)
        self.plotter.set_background("white")
        self.panels: list = []
        self._distance = 0.0   # camera distance last set here
        self.numbers, self.positions = [], np.zeros((0, 3))
        self.message = QtWidgets.QLabel("")
        self.message.setStyleSheet(f"color:{style.MUTED};")

        self.fraction = QtWidgets.QSlider(QtCore.Qt.Orientation.Horizontal)
        self.fraction.setRange(10, 98)
        self.fraction.setValue(75)
        self.fraction.setMaximumWidth(180)
        self.fraction.setToolTip(
            "Share of the density inside the surface. The isovalue follows, "
            "so compact and diffuse orbitals are both visible.")
        self.fraction_label = QtWidgets.QLabel("75 %")
        self.fraction.valueChanged.connect(
            lambda v: self.fraction_label.setText(f"{v} %"))
        self._redraw_timer = QtCore.QTimer(self, singleShot=True, interval=60)
        self._redraw_timer.timeout.connect(self.draw_surfaces)
        self.fraction.valueChanged.connect(
            lambda _: self._redraw_timer.start())
        reset = QtWidgets.QPushButton("Reset view")
        reset.clicked.connect(self.reset_camera)

        bar = QtWidgets.QHBoxLayout()
        bar.addWidget(QtWidgets.QLabel("Enclosed density"))
        bar.addWidget(self.fraction)
        bar.addWidget(self.fraction_label)
        bar.addSpacing(12)
        bar.addWidget(self.message, 1)
        bar.addWidget(reset)
        layout = QtWidgets.QVBoxLayout(self)
        layout.setContentsMargins(0, 0, 0, 0)
        layout.addWidget(self.plotter, 1)
        layout.addLayout(bar)
        self._split(False)

    # --- molecule -----------------------------------------------------------
    def set_molecule(self, numbers, positions) -> None:
        positions = np.asarray(positions, dtype=float)
        same = (len(positions) > 0 and list(numbers) == list(self.numbers)
                and np.allclose(positions, self.positions, atol=0.3))
        self.numbers, self.positions = list(numbers), positions
        self.panels = []
        for k in (0, 1):
            self.plotter.subplot(0, k)
            # plotter.clear() would empty both panels and drop the lights
            self.plotter.renderers[k].clear_actors()
            if self.numbers:
                self._draw_atoms()
        self.plotter.link_views()
        self._split(False)
        if not same:
            self.reset_camera()
        self.plotter.render()

    def _draw_atoms(self) -> None:
        for z in sorted(set(self.numbers)):
            pos = self.positions[[n == z for n in self.numbers]]
            radius = 0.18 if z == 1 else 0.13 + 0.17 * covalent_radii[z]
            ball = pv.Sphere(radius=radius, theta_resolution=24,
                             phi_resolution=24)
            self.plotter.add_mesh(
                pv.PolyData(pos).glyph(geom=ball, scale=False, orient=False),
                color=np.clip(jmol_colors[z] * 0.95, 0, 1), smooth_shading=True,
                specular=0.2)
        halves = {}
        for i, j in bonds(self.numbers, self.positions):
            mid = 0.5 * (self.positions[i] + self.positions[j])
            for a in (i, j):
                halves.setdefault(self.numbers[a], []).append(
                    pv.Line(self.positions[a], mid))
        for z, lines in halves.items():
            self.plotter.add_mesh(
                pv.merge(lines).tube(radius=0.07, n_sides=16),
                color=np.clip(jmol_colors[z] * 0.95, 0, 1),
                smooth_shading=True)

    def reset_camera(self) -> None:
        """Look along the smallest extent of the molecule."""
        if len(self.positions) == 0:
            return
        centred = self.positions - self.positions.mean(axis=0)
        _, _, axes = np.linalg.svd(np.vstack([centred, 1e-3 * np.eye(3)]))
        normal, up = axes[2], axes[1]
        # a bit from the side, so that surfaces look three-dimensional
        direction = normal + 0.35 * up + 0.25 * axes[0]
        self._distance = self._radius() * self._scale()
        focus = self.positions.mean(axis=0)
        self.plotter.subplot(0, 0)
        self.plotter.camera_position = [
            focus + direction / np.linalg.norm(direction) * self._distance,
            focus, up]
        if self.panels:
            self.draw_surfaces()
        self.plotter.renderers[0].reset_camera_clipping_range()
        self.plotter.render()

    # --- surfaces -----------------------------------------------------------
    def _split(self, two: bool) -> None:
        left, right = self.plotter.renderers[0], self.plotter.renderers[1]
        left.SetViewport(0, 0, 0.5 if two else 1, 1)
        right.SetViewport(0.5 if two else 1, 0, 1, 1)
        right.SetDraw(two)

    def show_panels(self, panels) -> None:
        self.panels = list(panels)
        self._split(len(self.panels) > 1)
        self.draw_surfaces()

    def clear_surfaces(self, message: str = "") -> None:
        self.show_panels([])
        self.message.setText(message)

    def draw_surfaces(self) -> None:
        notes, reach = [], 0.0
        centre = self.positions.mean(axis=0) if len(self.positions) else 0
        for k in (0, 1):
            self.plotter.subplot(0, k)
            # names are looked up in both panels, hence the number
            for name in ("positive", "negative", "title"):
                self.plotter.remove_actor(f"{name}{k}", render=False)
            if k >= len(self.panels):
                continue
            p = self.panels[k]
            level = isovalue(p.values, self.fraction.value() / 100, p.squared)
            image = pv.ImageData(dimensions=p.values.shape,
                                 spacing=(p.grid.spacing * BOHR2ANG,) * 3,
                                 origin=p.grid.origin * BOHR2ANG)
            image["v"] = p.values.ravel(order="F")
            for name, sign, color in (
                    ("positive", 1, style.POSITIVE),
                    ("negative", -1, style.NEGATIVE)):
                if level <= 0 or (sign * p.values).max() <= level:
                    continue
                surface = image.contour([sign * level], scalars="v")
                if surface.n_points:
                    reach = max(reach, np.linalg.norm(
                        surface.points - centre, axis=1).max())
                    self.plotter.add_mesh(
                        surface, name=f"{name}{k}", color=color,
                        opacity=0.55, ambient=0.25,
                        smooth_shading=True, show_scalar_bar=False,
                        specular=0.3, render=False, reset_camera=False)
            # the VTK fonts have no Greek letters
            title = p.title.replace("\u03b1", " alpha").replace(
                "\u03b2", " beta").replace("\u2212", "-")
            self.plotter.add_text(
                title, name=f"title{k}", font_size=9, viewport=True,
                position=(0.02, 0.95 - 0.025 * title.count("\n")),
                color=style.INK, render=False)
            notes.append(f"{level:.3g}")
        if notes:
            unit = "e/bohr\u00b3" if not self.panels[0].squared \
                else "bohr^\u22123/2"
            self.message.setText(f"isovalue \u00b1{' / '.join(notes)} {unit}")
        else:
            self.message.setText("")
        self._same_extent(max(self._radius(), reach)
                          if len(self.positions) else 0.0)
        self._fit(reach)
        self.plotter.render()

    def _same_extent(self, reach: float) -> None:
        """An invisible box around everything in both panels: they share the
        camera, and its clipping planes are set from the contents of one."""
        for k in (0, 1):
            self.plotter.subplot(0, k)
            self.plotter.remove_actor(f"extent{k}", render=False)
            if reach > 0:
                centre = self.positions.mean(axis=0)
                self.plotter.add_mesh(
                    pv.PolyData(np.array([centre - reach, centre + reach])),
                    name=f"extent{k}", opacity=0.0, point_size=1,
                    render=False, reset_camera=False)

    def _fit(self, reach: float) -> None:
        """Move the camera so that molecule and surfaces are in view, unless
        the user has zoomed."""
        camera = self.plotter.renderers[0].camera
        focus = np.array(camera.focal_point)
        line = np.array(camera.position) - focus
        distance = np.linalg.norm(line)
        if (not len(self.positions) or distance == 0
                or abs(distance - self._distance) > 1e-3 * distance):
            return
        self._distance = max(self._radius(), 1.1 * reach) * self._scale()
        camera.position = tuple(focus + line / distance * self._distance)
        self.plotter.renderers[0].reset_camera_clipping_range()

    def _radius(self) -> float:
        centred = self.positions - self.positions.mean(axis=0)
        return np.linalg.norm(centred, axis=1).max() + 1.5

    def _scale(self) -> float:
        """Camera distance per radius shown, for the narrower side."""
        two = len(self.panels) > 1
        width = self.plotter.width() / (2 if two else 1)
        aspect = min(1.0, width / max(1, self.plotter.height()))
        half = np.radians(self.plotter.renderers[0].camera.view_angle) / 2
        return 1.0 / (np.sin(half) * max(aspect, 0.2))

    # --- export -------------------------------------------------------------
    def save_image(self, filename: str) -> None:
        self.plotter.screenshot(filename, scale=2)

    def save_cubes(self, filename: str) -> list:
        """One cube file per panel; returns the names written."""
        stem = filename[:-5] if filename.endswith(".cube") else filename
        names = []
        for k, p in enumerate(self.panels):
            name = stem + (f"_{k + 1}" if len(self.panels) > 1 else "")
            write_cube(name + ".cube", p.values, p.grid, self.numbers,
                       self.positions / BOHR2ANG, p.title)
            names.append(name + ".cube")
        return names

    def close_view(self) -> None:
        self.plotter.close()
