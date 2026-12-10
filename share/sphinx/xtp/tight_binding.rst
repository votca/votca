.. _tight-binding:

Tight-binding Hamiltonians and quantum dynamics
###############################################

The coupling calculators of VOTCA-XTP (``iqm`` with ``dftcoupling`` for
holes and electrons, ``bsecoupling`` for excitons) can write, for every
pair of molecules, the full electronic Hamiltonian and overlap blocks of the
states they project on. The script ``xtp_tightbinding`` assembles these
blocks into one tight-binding (TB) Hamiltonian of the whole system, solves
it for delocalised eigenstates and optical spectra, and propagates
electronic states in time, coherently or coupled to a bath.

It is the coherent counterpart of the hopping models of
:doc:`transport_simulations`: there, charges and excitons jump between
molecules with Marcus rates (strong coupling to nuclear motion, weak
electronic coupling); here they are wave packets over the molecular states
(electronic coupling comparable to or larger than the coupling to nuclear
motion), with the nuclear motion entering as fluctuations of the Hamiltonian
or as a thermal bath.

The model and the equations of motion are derived in
:doc:`tight_binding_theory`. The script is installed with VOTCA when
``scipy``, ``lxml`` and ``h5py`` are available. ``xtp_tightbinding --help`` lists all options (see also the
:doc:`reference`).


Overview
********

========================= ==================================================== ===============================================
Model (``--model``)       Basis states                                         Couplings from
========================= ==================================================== ===============================================
``hole``                  frontier occupied MOs of every molecule              ``dftcoupling`` with ``output_tb``
``electron``              frontier unoccupied MOs of every molecule            ``dftcoupling`` with ``output_tb``
``transport``             both, as two uncoupled blocks                        ``dftcoupling`` with ``output_tb``
``singlet``, ``triplet``  Frenkel excitons (FE) of every molecule, charge-     ``bsecoupling`` with ``output_tb``
                          transfer (CT) states of every pair; with ``--sf``
                          triplet pairs (TT)
========================= ==================================================== ===============================================

A typical run:

.. code-block:: bash

   # static: eigenstates, weights, optical spectrum, HDF5 output
   xtp_tightbinding --model singlet --input iqm_out.xml --output tb.h5

   # dynamics: hole on molecule 12, Redfield master equation at 300 K
   xtp_tightbinding --model hole --input iqm_out.xml --positions pos.txt \
       --dynamics --init-frag 12 --propagation master \
       --noise-sigma 30 --noise-tau 10 --t-max 2000 --dt 5 --output tb.h5

Its output is a printed summary (basis, site energies, couplings,
eigenstates with their composition, oscillator strengths, a summary of the
dynamics) and, with ``--output``, an HDF5 file with all matrices and
results.


Input
*****

The input is a VOTCA jobs file whose jobs hold the coupling output of one
pair each, as written by ``xtp_parallel -e iqm`` (or by the ``coupling`` and
``excitoncoupling`` tools, wrapped into ``<job>`` entries with the two
segment ids). The TB blocks are only written on request:

.. code-block:: xml

   <!-- holes and electrons -->
   <dftcoupling>
     <levA>2</levA><levB>2</levB>       <!-- HOMO-1, HOMO and LUMO, LUMO+1 -->
     <output_tb>true</output_tb>
   </dftcoupling>

   <!-- excitons -->
   <bsecoupling>
     <spin>all</spin>                  <!-- singlet; triplet; all -->
     <output_tb>true</output_tb>
     <output_tb_sf>true</output_tb_sf> <!-- triplet pairs, for --sf -->
     ...
   </bsecoupling>

For holes and electrons a pair provides the blocks
:math:`H_{AA}, H_{BB}, H_{AB}` and overlaps :math:`S_{AB}` of the frontier
orbitals of both molecules projected on the dimer, and the monomer orbital
energies (Kohn-Sham, and GW quasiparticle energies with ``--qp-energies``
if they were computed). For excitons a pair provides the blocks of the
projected FE and CT states of the dimer (:math:`H_\mathrm{FE,FE}`,
:math:`H_\mathrm{FE,CT}`, :math:`H_\mathrm{CT,CT}` with their overlaps), the
monomer excitation energies and the transition dipoles of the projected
states.

Fragments are identified by their segment ids. A pair that is not in the
jobs file has no coupling.


The Hamiltonian
***************

The basis consists of the states of all fragments, plus the CT (and TT)
states of the pairs that keep them. Diagonal blocks are the site energies,
off-diagonal blocks the pair blocks. The basis is not orthogonal: the
eigenstates solve :math:`H c = E S c`, and the dynamics runs in the
Löwdin-orthogonalised basis [Lowdin:1950]_,

.. math::

   \tilde H = S^{-1/2} H S^{-1/2},

of the whole system. Orthogonalising each pair separately and using the
resulting effective couplings would not be equivalent: a molecule overlaps
with several neighbours, and the global transformation gives slightly
different nearest-neighbour couplings, small longer-range couplings and
site-energy shifts. The input therefore always keeps :math:`H` and
:math:`S` of every pair.

Site energies
=============

The site energies of the fragment states are the monomer energies of the
coupling output (``--fe-energies monomer``, default) or the diagonal of the
dimer-projected blocks averaged over all pairs of a fragment
(``--fe-energies dimer``, the same reference as the CT energies of the
pairs). Both are energies of molecules in vacuum. Environment effects
(polarization, electrostatics, static disorder) enter through files:

* ``--site-energies FILE`` replaces site energies,
* ``--site-corrections FILE`` adds to them,

with lines (eV, ``#`` starts a comment)

.. code-block:: text

   <frag> <state> <eV>          # fragment state, 1-based (label s_f12_1 = 12 1)
   TT <fragA> <fragB> <eV>      # triplet-pair energy (--sf)
   H <frag> <level> <eV>        # transport model: hole level (MO energy)
   E <frag> <level> <eV>        # transport model: electron level

For holes the values are MO energies: a hole is more stable on a molecule
with a *higher* HOMO.

Charge-transfer states
======================

For excitons, the CT states of a pair are either kept as basis states or
folded into effective couplings between the FE states of the pair. For each
pair the FE and CT states are Löwdin-orthogonalised and the effective
Hamiltonian of the kept states :math:`P` (FE, and TT with ``--sf``) is
computed with the CT states :math:`Q` folded in (symmetric quasi-degenerate
perturbation theory [VanVleck:1929]_),

.. math::

   H^\mathrm{eff}_{pq} = H_{pq} + \tfrac12\, V_{pQ}
   \left[(E_p - H_{QQ})^{-1} + (E_q - H_{QQ})^{-1}\right] V_{Qq},

which includes the second-order shifts of the site energies and couplings
between states of the same fragment through the CT states. A pair is folded
when :math:`\xi = \max |V_{pk}| / |E_p - E_k| < 0.3` (printed for every
pair), otherwise its CT states stay in the basis. ``--explicit-ct`` keeps
the CT states of all pairs; this is the safe choice when CT states are close
to the FE states or when optical spectra matter.

Singlet fission
===============

With ``--sf`` (singlet model, ``output_tb_sf``) every pair gets a
triplet-pair state :math:`|T_1^A T_1^B\rangle` (singlet-coupled), with
energy :math:`E_{T_1}(A) + E_{T_1}(B)` (no binding; override with ``TT``
lines of the energy files). It couples to the CT states of its pair; the
couplings follow from the :math:`T_1` amplitudes and the
orthogonalised LUMO-HOMO couplings of the two molecules. For folded pairs
the CT states mediate an effective FE-TT coupling.

``--tt-separation`` (with ``--sf``, and ``spin all`` in ``bsecoupling``)
adds the triplet pairs of molecules that are not a computed pair, up to
``--tt-max-hops`` steps apart in the graph of pairs, and couples TT states
that share a molecule by triplet hopping,
:math:`\langle T_i T_k | H | T_i T_j\rangle = J_T(j,k)`, with the
:math:`T_1`-:math:`T_1` coupling of pair :math:`(j,k)` from its triplet
channel. The population of separated triplets (two or more steps apart) is
reported in the dynamics.

Transition dipoles and spectra
==============================

Fragment states carry the monomer transition dipoles, explicit CT states
the dipoles of the projected CT states, and folded pairs add the
first-order CT admixture to the dipoles of their FE (and TT) states, so that
CT and TT states borrow intensity. The oscillator strengths of the
eigenstates, :math:`f_n = \tfrac23 E_n |\mu_n|^2` (atomic units), and a
broadened absorption spectrum are printed and written to the HDF5 file.


Eigenstates
***********

All eigenstates are computed for small systems. ``--n-states N`` gives the
lowest :math:`N` (sparse solver), with ``--highest`` the highest (e.g. the
top of a hole band). For each eigenstate the output lists its energy, the
inverse participation ratio, its Mulliken weight on the classes of basis
states (FE, CT, TT; hole, electron) and on the fragments, and its dominant
basis state. For more than 12 fragments only the three largest fragment
weights are printed; all weights are in the HDF5 file.


Dynamics
********

``--dynamics`` propagates an initial state for ``--t-max`` fs and records
the observables every ``--dt`` fs.

Initial states
==============

================ ==================================================================
``--init-state`` State
================ ==================================================================
``site``         one basis state: fragment ``--init-frag``, state ``--init-state-idx``
``gaussian``     Gaussian wave packet of width ``--init-sigma`` around ``--init-frag``
                 (in Angstrom with ``--positions``)
``eigen``        eigenstate ``--init-eigen`` (0 = lowest)
``optical``      :math:`\hat\mu\cdot\mathbf e|0\rangle` projected on the basis,
                 ``--polarization x|y|z``, or ``iso``: the isotropic (mixed) average
``thermal``      Boltzmann mixture of the eigenstates at ``--temperature`` (mixed)
================ ==================================================================

Mixed initial states need the stochastic or the master-equation propagation.

Propagators
===========

``--propagation coherent``
   Unitary evolution under :math:`\tilde H`, exact through its eigenbasis.
   No dephasing, no relaxation.

``--propagation sse``
   Stochastic Schrödinger equation: each of ``--n-realisations`` pure states
   evolves under :math:`\tilde H + \delta H(t)`, with :math:`\delta H` an
   Ornstein-Uhlenbeck (OU) process,
   :math:`\langle \delta\varepsilon(t)\delta\varepsilon(0)\rangle
   = \sigma^2 e^{-|t|/\tau}`, held constant over a step and propagated
   exactly. The density matrix is the average over the realisations. The
   noise is classical: it dephases and drives the populations towards equal
   weights, without detailed balance (the high-temperature limit; for
   static noise, :math:`\tau \gg t`, it is an ensemble average over static
   disorder). It is the only propagator that also takes fluctuating
   couplings. The step must be short against the shortest correlation time,
   ``--dt`` :math:`< \tau/5`.

``--propagation master``
   Markovian quantum master equation at ``--temperature``
   (:doc:`tight_binding_theory`, Equations of motion). The baths have
   the OU spectrum, corrected for detailed balance,

   .. math::

      C(\omega) = \frac{2\sigma^2\tau}{1 + \omega^2\tau^2}\,
      \frac{\beta\hbar\omega}{1 - e^{-\beta\hbar\omega}},

   so that populations relax towards the thermal state; for holes the
   energy of a hole in level :math:`\varepsilon` is :math:`-\varepsilon`.
   ``--master-form`` selects

   * ``redfield`` (default): the full Bloch-Redfield equation
     [Redfield:1957]_, [Breuer:2002]_ (Lamb shift neglected). It keeps the
     coherences between eigenstates, so a local excitation in an extended
     system first spreads with the coherent dynamics and then diffuses.
     Cost :math:`O(N^3)` per right-hand side for :math:`N` basis states
     (about 60 ms for 400 states); positivity of :math:`\rho` is not
     guaranteed, and the most negative eigenvalue is reported.
   * ``davies``: the secular (Davies) form [Davies:1974]_ in the eigenbasis,
     with (near-)degenerate levels treated together. Positive, with the Gibbs
     state as stationary state, but only valid when the level spacings
     exceed :math:`\hbar` times the relaxation rates. In extended systems
     (many levels in a band) it spreads local excitations unphysically fast:
     the run reports the median of :math:`\hbar\,\Gamma/\Delta E` as
     *secular ratio* and warns above 1.

   Both are second order in the system-bath coupling and Markovian. They
   hold for a fast bath, :math:`\sigma\tau/\hbar < 1` (the run warns
   otherwise), and a reorganisation energy :math:`\lambda = \sigma^2/2kT`
   small against the electronic couplings. Relaxation over gaps much larger
   than :math:`\hbar/\tau` (e.g. from a singlet to a triplet pair 0.5 eV
   below) is suppressed by the Lorentzian tail of the spectrum, and polaron
   effects (band narrowing) are not included.

Choosing a propagator
---------------------

.. list-table::
   :header-rows: 1
   :widths: 60 40

   * - Situation
     - Propagator
   * - eigenstates, spectra, short-time coherent motion
     - ``coherent`` (or static only)
   * - thermal relaxation and transport, fast bath, weak coupling to the
       bath
     - ``master`` (``redfield``)
   * - small systems (dimers, few molecules) with well separated levels
     - ``master --master-form davies``
   * - slow or strong fluctuations, fluctuating couplings (dynamic
       disorder, transient localisation)
     - ``sse``
   * - incoherent hopping (reorganisation energy large against the
       couplings)
     - KMC, :doc:`transport_simulations`

Baths and fluctuations
======================

Site-energy fluctuations act through independent baths ``--bath``:

* ``state``: one bath per basis state (amplitude 1; a TT state
  :math:`\sqrt2`, two triplets),
* ``fragment``: one bath per molecule, shared by all its states; a CT state
  couples with :math:`1/\sqrt2` to both molecules, a TT state with 1.

``--bath-ct-scale`` and ``--bath-tt-scale`` multiply the amplitudes of CT
and TT states. ``--noise-sigma`` (meV) and ``--noise-tau`` (fs) give every
bath the same :math:`\sigma` and :math:`\tau`.

Different parameters per molecule, state or pair, and fluctuating
couplings, are given in a noise-model file, ``--noise-model FILE`` (meV and
fs; entries not given use ``--noise-sigma`` and ``--noise-tau``):

.. code-block:: text

   site <frag> <state> <sigma> <tau> [hole|electron]   # one state (state bath)
   site <frag> * <sigma> <tau> [hole|electron]         # all states of a fragment
   ct <sigma> <tau>                                    # CT state energies (state bath)
   tt <sigma> <tau>                                    # TT state energies (state bath)
   pair <fragA> <fragB> rel <f> <tau>                  # coupling fluctuations of a pair
   pair <fragA> <fragB> abs <sigma> <tau>
   pair * rel <f> <tau>                                # default for all pairs

A coupling fluctuation is one OU coordinate :math:`x(t)` per pair
(:math:`\langle x^2\rangle = 1`), the motion of the two molecules relative
to each other. It scales all coupling elements of the pair together (its
FE-FE, FE-CT, CT-CT and CT-TT elements, its folded couplings and the
triplet hops it carries) and their overlaps, i.e. its effective couplings

.. math::

   \delta \tilde H(t) = s\,x(t)\, S^{-1/2} K S^{-1/2}, \qquad
   K_{ab} = H_{ab} - \tfrac12 (H_{aa} + H_{bb})\, S_{ab},

with :math:`s = f` (``rel``) or :math:`s = \sigma/\max|K|` (``abs``). For an
isolated pair this scales the orthogonalised coupling exactly. In the
transport model the hole and electron couplings of a pair share the
coordinate. ``--noise-coupling-rel F`` with ``--noise-coupling-tau`` sets
the same relative fluctuation for all pairs without a file. Slow coupling
fluctuations of a sizeable fraction of the coupling are the origin of
transient localisation in organic semiconductors [Troisi:2006]_,
[Fratini:2016]_; site-energy noise alone is the Haken-Strobl-Reineker
picture [Haken:1973]_.

The master equations take per-bath :math:`\sigma` and :math:`\tau`
(``davies``: a single :math:`\tau`); coupling fluctuations are implemented
for the stochastic propagation only. Where the parameters come from (time
correlations of site energies and couplings along molecular dynamics,
frozen-phonon estimates, literature values) is up to the user.

Observables
===========

For every output time: the populations of the fragments (Mulliken; CT and
TT states count half to each molecule), purity :math:`\mathrm{Tr}\rho^2`,
von Neumann entropy, inverse participation ratio, with ``--sf`` the
triplet-pair population and with ``--tt-separation`` the population of
separated triplets. The stochastic propagation also reports the
decoherence time (purity :math:`1/e`).

With ``--positions`` the output contains the spread of the excitation,
:math:`\langle r^2\rangle - \langle r\rangle^2` of the density
(Angstrom\ :sup:`2`), and its covariance tensor, whose projection
:math:`u^T T u` is the spread along a unit vector :math:`u`. The stochastic
propagation also reports the mean spread of the single wave packets; the
total spread is larger by the wandering of their centres (law of total
variance), which in the transient-localisation picture is what carries the
excitation. The printout lists the spread along the main axes and the local
exponent :math:`\alpha` of :math:`\langle r^2\rangle \sim t^\alpha` over
the last doubling of time.

Transport is read from the time dependence of the spread, not only from a
diffusion constant. The motion starts ballistic (:math:`\alpha = 2`) and
may become diffusive (:math:`\alpha = 1`), stay sub-diffusive
(:math:`\alpha < 1`, trapping in disorder or a hot carrier cooling down),
or stop (:math:`\alpha \to 0`, localisation); the time-dependent
diffusivity :math:`D(t) = \tfrac12\, \mathrm d\langle \Delta x^2\rangle/
\mathrm dt` rises, levels off or falls accordingly, and is what
time-resolved experiments probe. A diffusion coefficient, and a mobility
:math:`\mu = eD/kT`, exist only where :math:`D(t)` has a plateau before the
excitation reaches the boundaries of the system.


Output file
***********

``--output FILE.h5`` writes

========================= ===========================================================================
Group                     Content
========================= ===========================================================================
``/metadata``             model, dimensions, source of the site energies
``/basis``                labels, fragment ids, state types (FE, CT, TT, hole, electron), pairs of CT/TT
``/hamiltonian``          :math:`H` and :math:`S` (CSR)
``/eigenstates``          energies, eigenvectors, participation ratios, class and fragment weights
``/optical``              oscillator strengths, transition dipoles, spectrum (excitons)
``/pairs/<fA>_<fB>``      the pair blocks as read, :math:`\xi`
``/dynamics/<mode>``      ``t``, ``populations``, ``purity``, ``entropy``, ``ipr``, ``msd``,
                          ``spread_tensor``, ``packet_msd`` (sse), ``TT_population``,
                          ``TT_separated_population``; parameters as attributes
========================= ===========================================================================


Limitations
***********

* Site energies and couplings are those of the coupling calculation (vacuum
  or the embedding used there); the environment enters only through the
  energy files.
* The master equations are second order in the bath coupling and Markovian:
  no polaron band narrowing, no multi-phonon relaxation over large gaps,
  no fluctuating couplings. Strong or slow fluctuations need the stochastic
  propagation, which has no detailed balance.
* The CT states of folded pairs are treated in second order; near-resonant
  CT states need ``--explicit-ct``.
* Triplet pairs have no binding energy of their own and no transition
  dipole except through CT admixture; separated triplet pairs couple only by
  one-triplet hops.
* The Redfield propagation scales as :math:`O(N^3)` per step and is
  practical up to about a thousand basis states.
