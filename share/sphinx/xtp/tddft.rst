.. _tddft:

Linear-Response TDDFT
#####################

VOTCA-XTP computes linear-response TDDFT excitations [Casida:1995]_ on
the Kohn-Sham orbitals of a DFT run. It supports closed shells (singlets
and triplets) and unrestricted references (UKS), the full response and the
Tamm-Dancoff approximation (TDA), and the adiabatic LDA, GGA and global
hybrid functionals of libxc. The excitations are stored next to any GW-BSE
data in the same orb file. The analysis tools and the QM/MM scheme can use
them in place of the BSE excitations, including their relaxed densities.


Theory
******

In the Casida form the excitation energies :math:`\Omega` and
amplitudes :math:`X, Y` solve

.. math::

    \begin{pmatrix} A & B \\ -B & -A \end{pmatrix}
    \begin{pmatrix} X \\ Y \end{pmatrix}
    = \Omega
    \begin{pmatrix} X \\ Y \end{pmatrix},

with, for occupied orbitals :math:`i, j`, virtual orbitals :math:`a, b`
and spins :math:`\sigma, \tau`,

.. math::

    A_{ia\sigma,jb\tau} &= \delta_{ij}\delta_{ab}\delta_{\sigma\tau}
    (\epsilon_{a\sigma} - \epsilon_{i\sigma})
    + (ia\sigma|jb\tau)
    - a_x \delta_{\sigma\tau} (ij\sigma|ab\sigma)
    + (ia\sigma|f_\mathrm{xc}^{\sigma\tau}|jb\tau), \\
    B_{ia\sigma,jb\tau} &= (ia\sigma|jb\tau)
    - a_x \delta_{\sigma\tau} (ib\sigma|ja\sigma)
    + (ia\sigma|f_\mathrm{xc}^{\sigma\tau}|jb\tau).

:math:`a_x` is the exact-exchange fraction of the functional and
:math:`f_\mathrm{xc}^{\sigma\tau} = \delta^2 E_\mathrm{xc} / \delta\rho_\sigma
\delta\rho_\tau` is the adiabatic xc kernel at the ground-state spin
densities. These are the BSE matrices of :doc:`elstruc_theory`, with
three changes:

* the quasiparticle energies are replaced by the Kohn-Sham energies,
* the screened interaction :math:`W` is replaced by the bare Coulomb
  interaction scaled by :math:`a_x` (no RPA screening),
* the kernel :math:`f_\mathrm{xc}` is added to :math:`A` and :math:`B`.

TDDFT therefore runs on the BSE code: the same RI integrals, Davidson
and full solvers, closed-shell spin adaptation and unrestricted blocks.
:math:`f_\mathrm{xc}` acts on trial vectors through their symmetrized
transition densities on the integration grid,
:math:`T_\sigma = \tfrac12 (C_{v\sigma} X_\sigma C_{c\sigma}^T + \text{h.c.})`.
For closed shells, singlets use :math:`T_\alpha = T_\beta` and triplets
:math:`T_\beta = -T_\alpha`. :math:`A` and :math:`B` share one grid pass
per trial vector.

This form does not cover range-separated hybrids or meta-GGAs.


Running TDDFT
*************

``tddft`` is a task of ``dftgwbse`` with its own options block:

.. code-block:: xml

   <dftgwbse>
     <tasks>input,dft,parse,tddft</tasks>
     <tddft>
       <nroots>10</nroots>
       <spin>both</spin>
     </tddft>
   </dftgwbse>

With ``tasks tddft`` alone it runs on the DFT orbitals of an existing orb
file, also one that already holds GW-BSE or QSGW results. With
``tddft,gwbse`` both run, TDDFT first. The functional is that of the DFT
run.

.. list-table::
   :header-rows: 1
   :widths: 22 14 64

   * - Option
     - Default
     - Meaning
   * - ``nroots``
     - ``10``
     - Number of excitations.
   * - ``tda``
     - ``false``
     - Tamm-Dancoff approximation (:math:`B = 0`) instead of the full
       response.
   * - ``spin``
     - ``singlets``
     - Closed shells: ``singlets``, ``triplets`` or ``both``. Ignored for
       unrestricted references, which give UKS excitations (``xuN``) with
       their :math:`\langle S^2 \rangle`.
   * - ``vmin``, ``cmax``
     - ``0``, ``-1``
     - Excitation window (0-based MO indices; ``-1``: all virtuals).
   * - ``ignore_corelevels``
     - ``false``
     - Frozen core: the core levels (counted as for
       ``gwbse.ignore_corelevels``) leave the excitation space, and
       ``vmin`` is raised to their number. Shifts valence excitations by
       about a meV.
   * - ``auxbasisset``
     - (DFT run)
     - Auxiliary basis of the RI integrals.
   * - ``integration_grid``
     - (DFT run)
     - Grid for :math:`f_\mathrm{xc}`.
   * - ``print_weight``
     - ``0.1``
     - Smallest weight of a transition in the printout.
   * - ``davidson.*``
     - as BSE
     - ``correction``, ``tolerance``, ``update``, ``maxiter``.

The results are stored in the orb file group ``TDDFT``: energies,
amplitudes, transition dipoles, window, TDA flag, functional, auxiliary
basis and grid. The GW-BSE data are not changed. The summary XML gets a
``<TDDFT>`` section with the levels ``tddft_singlets``,
``tddft_triplets`` or ``tddft_uks``, each with its energy, oscillator
strength and, if available, :math:`\langle S^2 \rangle` and the symmetry
label.

The memory is dominated by the RI three-center integrals of the window
``vmin`` to ``cmax``, :math:`n^2 N_\mathrm{aux}` doubles with
:math:`n = \mathtt{cmax} - \mathtt{vmin} + 1`, twice for unrestricted
references (about 5 GB for the anthracene cation in def2-TZVP, 18 GB for
the pentacene cation). ``ignore_corelevels`` reduces it.

Most of the cost is the evaluation of :math:`f_\mathrm{xc}` on the grid.
For the naphthalene cation (def2-TZVP, UKS PBE0, 30 roots) a full solve
takes 14 minutes on two cores.


Analysis
********

TDDFT states are not a separate state type. Instead,
``Orbitals::TDDFTView()`` returns a copy of the orbitals in which the
BSE slots hold the TDDFT excitations. Code written for BSE states then
works unchanged. The tools ``spectrum``, ``gencube``, ``orb2mol`` and
``excitondipoles`` have an option ``tddft`` (default ``false``); with
``true``, state names such as ``s1``, ``t1`` or ``xu1`` refer to the
TDDFT states. ``spectrum`` handles UKS excitations for both BSE and
TDDFT. The coupling and diabatization tools still use only BSE states.


TDDFT in QM/MM
**************

In ``qmmm`` the option ``qmregion.excitations tddft`` replaces GW-BSE by
TDDFT for excitons (``sN``, ``tN``, and ``xuN`` of an open-shell
reference). The options go in ``qmregion.tddft``. State tracking,
energies and densities work as for GW-BSE (:doc:`embedded_gwbse`). There
are no quasiparticle states, so ``pqpN`` and ``dqpN`` need GW.

The polar regions are polarized by the relaxed density of the tracked
state by default (``relaxed_density auto``; see below). This needs:

* the xtp DFT package with an auxiliary basis,
* no ECP and no DFT-in-DFT embedding,
* TDDFT on the grid and auxiliary basis of the ground state (no
  different ``tddft.integration_grid`` or ``tddft.auxbasisset``).

Open-shell ``xuN`` states run in the state-specific loop with their
relaxed density, as with GW-BSE. Forces (``compute_forces``) are not
available for TDDFT states.


Relaxed densities
*****************

The relaxed density of a TDDFT state comes from the same Lagrangian as
for the BSE (:ref:`excited-state-gradients`), in a TDDFT mode
(``BSEGradientInput::tddft``, ``BSEGradientInputUKS::tddft``). The
energies are the Kohn-Sham energies, the direct term is :math:`a_x v`,
and there is no screening response. The xc kernel adds

.. math::

    \Omega_\mathrm{xc} = \sum_{\sigma\tau}
    \langle T_\sigma | f_\mathrm{xc}^{\sigma\tau} | T_\tau \rangle,

with :math:`T_\sigma` the symmetrized transition densities built from
:math:`X + Y`. Its derivative has two parts:

* an orbital part :math:`2\langle G_\sigma, \mathrm{d}T_\sigma\rangle`,
  :math:`G_\sigma = \sum_\tau f_\mathrm{xc}^{\sigma\tau} T_\tau`, which
  enters :math:`Q`;
* the dependence of :math:`f_\mathrm{xc}` on the ground-state spin
  densities, :math:`\sum_\sigma \mathrm{Tr}(K_\sigma\, \mathrm{d}P_\sigma)`
  with the third functional derivative contracted twice with :math:`T`.
  :math:`K_\sigma = \mathrm{d}G_\sigma/\mathrm{d}t` at
  :math:`P + tT` is obtained by central differences (:math:`h = 10^{-4}`)
  and enters the source of the Z-vector equation
  [Furche:2002]_.

``DFTEngine::RelaxedDensityMatrixTDDFT`` returns the ground-state density
plus the relaxed difference density of a stored TDDFT state. It checks
that the TDDFT run used the functional and grid of the ground state, and
that the excitation energy rebuilt from the orb file matches the stored
one. The ``dftgwbse`` option ``relaxed_density`` covers only BSE states.


Validation
**********

Excitation energies agree with PySCF (same basis, density-fitting basis
and functional) to 0.1 meV:

.. list-table::
   :header-rows: 1
   :widths: 45 20 35

   * - System
     - Roots
     - Agreement
   * - water/def2-SVP, PBE0, singlets and triplets, full and TDA
     - 32
     - 0.1 meV
   * - NH\ :sub:`2`/def2-SVP, UKS, full and TDA
     - 16
     - exact
   * - naphthalene\ :sup:`+`/def2-TZVP, UKS PBE0
     - 30
     - 0.1 meV, same :math:`\langle S^2\rangle` and symmetry labels

The relaxed densities are checked against finite fields:
:math:`\mathrm{d}\Omega/\mathrm{d}F_z = -\mathrm{Tr}(z \tilde P)` for
water (3-21G, PBE0 S1 and T1 full and TDA, PBE S1) and the water cation
(UKS PBE0 full and TDA, PBE). All cases agree to :math:`1.2\times
10^{-5}`, most to :math:`10^{-6}`. Without the xc-kernel terms the
deviation is about :math:`10^{-3}` (``unit_test_tddft``).


Limitations
***********

* Adiabatic LDA, GGA and global hybrids only; no range-separated hybrids
  or meta-GGAs.
* No nuclear gradients for TDDFT states.
* The unrestricted response of open-shell references is not spin
  adapted: excitations with three open shells can mix with the quartet.
  Check them with :math:`\langle S^2 \rangle`, as for UKS GW-BSE.
