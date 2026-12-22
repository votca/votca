Window for inputs and results
#############################

``xtp_gui`` opens a window with two parts: *Results* shows the content of
``.orb`` files, *Input* writes the options file of a ``dftgwbse`` run. It does
not start calculations.

::

  $ xtp_gui                                   # empty window
  $ xtp_gui g0w0/molecule.orb qsgw/molecule.orb   # results, several files
  $ xtp_gui molecule.xyz                      # input for a molecule
  $ xtp_gui --text molecule.orb               # tables in the terminal

It is installed with ``pyxtp`` (see :doc:`pyxtp`) and needs some more Python
modules, except with ``--text``. CMake reports whether they are there but does
not install them::

  $ python -m pip install PySide6-Essentials pyvista pyvistaqt matplotlib scipy

The ``.orb`` file contains the basis set, so it can be copied from the computer
of the calculation and opened elsewhere. Symmetry labels are taken from
``<job_name>_summary.xml`` if it is in the same directory.

Results
*******

*Excitations* lists the GW-BSE or TDDFT states with energy, oscillator
strength, :math:`\langle S^2\rangle` (open shells) and main transition. A
selected state is shown in 3D as pair of natural transition orbitals, as
difference density or as hole and electron density; these densities are
unrelaxed. The orbitals of a single transition are shown by selecting it in the
list below. *Levels* shows Kohn-Sham and quasiparticle energies and their
orbitals.

The surfaces enclose a given share of the density (of the absolute value, for
densities with two signs) instead of having a fixed isovalue, so that compact
and diffuse orbitals are both visible. The isovalue is given below the view.

*Compare* pairs the states of all open files with those of a reference. The
pairing maximises the overlap of the excitation amplitudes

.. math::

  \left| \sum_{\sigma v c} X^{(1)}_{\sigma v c}
  \left( U^\sigma_\text{occ} X^{(2)}_\sigma
  (U^\sigma_\text{virt})^T \right)_{vc} \right| ,
  \qquad U^\sigma = (C^{(1)}_\sigma)^T S\, C^{(2)}_\sigma ,

with the orbital overlaps :math:`U` between the two calculations. The method,
the basis set and, if the molecule keeps its orientation, the geometry may
differ. States without a counterpart of an overlap of at least 0.5 are left
unpaired. Mixing between degenerate states lowers the overlaps.

Images, cube files and tables (csv) are saved from the *File* menu.

Input
*****

*Calculation* has the common settings, *All options* all options of
``dftgwbse`` with their descriptions and defaults, taken from the option files
in :envvar:`VOTCASHARE`. Charge and multiplicity, the values of the options and
the elements covered by the basis sets are checked. *Write input* saves
``options.xml`` and ``<job_name>.xyz``; only options that differ from their
default (and the main settings) are written. An existing options file can be
loaded and changed.

From Python
***********

The window uses two modules that work without it::

  from pyxtp.results import OrbFile, pair_states

  g0w0, qsgw = OrbFile("g0w0/molecule.orb"), OrbFile("qsgw/molecule.orb")
  states = qsgw.states["bse_uks"]     # or bse_singlet, tddft_uks, ...
  states.energies, states.oscillator_strengths, states.s2
  states.transitions(0)               # of the first state
  for pair in pair_states(g0w0.states["bse_uks"], states):
      print(pair.first, pair.second, pair.overlap)

  from pyxtp.inputs import InputModel

  model = InputModel()
  model.apply_method(tddft=True, gw="QSGW")
  model["dftpackage.basisset"] = "def2-tzvp"
  model["dftpackage.auxbasisset"] = "aux-def2-tzvp"
  model.write("options.xml")
