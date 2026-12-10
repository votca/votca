.. _tight-binding-theory:

Tight-binding Theory
####################

This section describes the model behind ``xtp_tightbinding``: how a
tight-binding Hamiltonian of a molecular system is built from pair
calculations, how the nuclear motion enters as a bath, and the equations of
motion used for the dynamics. The practical use of the tool is described in
:doc:`tight_binding`.

The starting point is the diabatic picture of :doc:`transfer_theory`:
electronic excitations (a hole, an electron, an exciton) are expanded in
states localised on single molecules, approximated by the states of the
isolated molecules, and coupled by matrix elements computed for pairs. The
rate models of :doc:`transport_theory` treat these couplings in second order
(Marcus rates). Here the electronic problem is solved without that
approximation; the nuclear motion is the perturbation instead.


Model Hamiltonian
*****************

Pair blocks from projection
===========================

For a pair of molecules :math:`A, B`, the states of the isolated molecules
are projected onto the states of the dimer [Baumeier:2010]_. For holes and
electrons the monomer orbitals :math:`\phi_i` (frontier orbitals of
:math:`A` and :math:`B`, expressed in the basis of the dimer) are projected
onto the dimer orbitals :math:`\psi_k` with energies :math:`\varepsilon_k`,

.. math::

   H_{ij} = \sum_k \langle\phi_i|\psi_k\rangle\, \varepsilon_k\,
            \langle\psi_k|\phi_j\rangle, \qquad
   S_{ij} = \sum_k \langle\phi_i|\psi_k\rangle \langle\psi_k|\phi_j\rangle .

The blocks :math:`H_{AA}, H_{BB}, H_{AB}` and :math:`S_{AB}` are the
dimer Hamiltonian in the space of the monomer orbitals, and :math:`S` is the
overlap of the projected orbitals. For excitons the same construction is
made with two-particle states [Wehner:2017]_: Frenkel excitons (FE), the
BSE eigenstates of the monomers, and charge-transfer (CT) states, products
of a hole in an occupied orbital of one molecule and an electron in an
unoccupied orbital of the other, projected onto the BSE eigenstates of the
dimer. The result is, per pair, the matrix of the dimer Hamiltonian in the
basis FE(:math:`A`), FE(:math:`B`), CT(:math:`AB`), CT(:math:`BA`), with
its overlap.

The system Hamiltonian
======================

The basis of the whole system consists of the states :math:`|i\rangle` of
all molecules (frontier orbitals, or FE states) and, where kept, the CT and
triplet-pair states of the pairs. The diagonal elements are site energies
(by default the energies of the isolated molecules; environment effects
are added through energy files), the off-diagonal blocks are those of the
pairs. Pairs that were not computed have no coupling. The basis is
non-orthogonal, and the stationary states solve

.. math::

   H c = E\, S c .

The dynamics uses the Löwdin-orthogonalised basis [Lowdin:1950]_,

.. math::

   \tilde H = S^{-1/2} H S^{-1/2}, \qquad
   \tilde c = S^{1/2} c ,

which keeps the states as close as possible to the localised ones. The
transformation is made for the whole system and not pair by pair. To first
order in :math:`\Delta = S - 1`,

.. math::

   \tilde H \approx H - \tfrac12 (\Delta H + H \Delta), \qquad
   \tilde H_{ab} \approx H_{ab} - \tfrac12 (H_{aa} + H_{bb})\, S_{ab}
   - \tfrac12 \sum_{c \ne a,b} (S_{ac} H_{cb} + H_{ac} S_{cb}) ,

so that a molecule with several neighbours gets, besides the pairwise
effective couplings :math:`H_{ab} - \tfrac12(H_{aa}+H_{bb}) S_{ab}`,
couplings to second neighbours and shifts of its site energy through the
overlaps with all of them.

Charge-transfer states
======================

CT states lie usually well above the FE states, but mediate couplings
between them (superexchange). For a pair whose CT states are far from the FE
states they are eliminated: with the kept states :math:`P` (FE, and the
triplet pair, below) and the CT states :math:`Q` of a pair, after Löwdin
orthogonalisation of the pair basis, quasi-degenerate perturbation theory
in its symmetric (van Vleck) form [VanVleck:1929]_ gives

.. math::

   H^\mathrm{eff}_{pq} = H_{pq} + \frac12 \sum_{k,l \in Q} V_{pk}
   \left[ (E_p - H_{QQ})^{-1} + (E_q - H_{QQ})^{-1} \right]_{kl} V_{lq},
   \qquad V = H_{PQ},\; E_p = H_{pp} .

It contains the second-order shifts of the site energies (:math:`p = q`),
the effective coupling between the FE states of the two molecules, and
couplings between different FE states of the same molecule through the CT
states. The expansion parameter is

.. math::

   \xi = \max_{p \in P,\, k \in Q} \frac{|V_{pk}|}{|E_p - H_{kk}|} ;

pairs with :math:`\xi \ge 0.3` keep their CT states as basis states. The
CT states also carry transition dipoles; in first order (in the
orthogonalised pair basis) the folded CT admixture adds :math:`\sum_k \mu_k (E_p - H_{QQ})^{-1}_{kl} V_{lp}` to the
dipole of state :math:`p`.

Triplet pairs
=============

In singlet fission a singlet exciton converts into a pair of triplets on
two molecules, coupled to an overall singlet,

.. math::

   |{}^1(T_A T_B)\rangle = \tfrac{1}{\sqrt3}\left( |T_A^{+} T_B^{-}\rangle
   + |T_A^{-} T_B^{+}\rangle - |T_A^{0} T_B^{0}\rangle \right) .

Its energy is approximated by :math:`E_{T_1}(A) + E_{T_1}(B)` (no binding
between the triplets). The direct coupling to the FE states is a
two-electron term and small; the dominant path runs through the CT states.
With the triplet amplitudes :math:`X^{A}_{ia}` of molecule :math:`A`
(occupied :math:`i`, unoccupied :math:`a`, in the orbital window of the CT
states) and the one-particle couplings :math:`F_{aj}` between an unoccupied
orbital of :math:`A` and an occupied orbital of :math:`B` (from the
quasiparticle Hamiltonian of the dimer, Löwdin-orthogonalised over the
monomer orbitals), the coupling to the CT state with the hole in orbital
:math:`i` of :math:`A` and the electron in orbital :math:`b` of :math:`B` is

.. math::

   \langle \mathrm{CT}_{A^+B^-}(i,b) | H | {}^1(T_A T_B) \rangle
   = \sqrt{\tfrac32}\, \left( X^{A} F X^{B} \right)_{ib} ,

and the same with :math:`A` and :math:`B` exchanged; the factor follows
from the spin coupling of the CT singlet and the triplet pair.

Separated triplet pairs :math:`|{}^1(T_i T_k)\rangle` of molecules that are
not neighbours are reached by triplet hops. A hop of the triplet on
molecule :math:`j` to molecule :math:`k` conserves the spin projection of
each triplet, so every component of the singlet-coupled pair hops with the
same :math:`T_1`-:math:`T_1` coupling :math:`J_T(j,k)`, and

.. math::

   \langle {}^1(T_i T_k) | H | {}^1(T_i T_j) \rangle = J_T(j,k) .


Coupling to nuclear motion
**************************

The nuclear motion modulates site energies and couplings. It is described
by a system-bath Hamiltonian

.. math::

   H = \tilde H + \sum_\beta A_\beta \otimes B_\beta + H_\mathrm{bath} ,

with system operators :math:`A_\beta` and independent bath operators
:math:`B_\beta` of zero mean and correlation functions
:math:`C_\beta(t) = \langle B_\beta(t) B_\beta(0) \rangle`.

Correlation functions
=====================

All baths have the correlation of an Ornstein-Uhlenbeck (OU) process: a
Gaussian fluctuation of variance :math:`\sigma^2` that decays exponentially
with correlation time :math:`\tau`,

.. math::

   C^\mathrm{cl}(t) = \sigma^2 e^{-|t|/\tau}, \qquad
   C^\mathrm{cl}(\omega) = \int \mathrm{d}t\, e^{i\omega t} C^\mathrm{cl}(t)
   = \frac{2\sigma^2\tau}{1 + \omega^2\tau^2} .

This classical spectrum is symmetric in :math:`\omega`. A quantum bath at
temperature :math:`T` emits and absorbs energy in the ratio
:math:`C(-\omega) = e^{-\beta\hbar\omega} C(\omega)` (detailed balance),
which is imposed by

.. math::

   C(\omega) = C^\mathrm{cl}(\omega)\,
   \frac{\beta\hbar\omega}{1 - e^{-\beta\hbar\omega}} ,

with :math:`\omega > 0` an energy loss of the system. This is exactly the
spectrum of an overdamped Brownian oscillator (Drude-Lorentz spectral
density),

.. math::

   C(\omega) = 2\hbar\, J(\omega)\, [1 + n(\omega)], \qquad
   J(\omega) = \frac{2\lambda\, \omega\gamma}{\omega^2 + \gamma^2}, \qquad
   \lambda = \frac{\sigma^2}{2kT},\; \gamma = \frac1\tau ,

with the Bose occupation :math:`n(\omega)`: the fluctuation :math:`\sigma`
at temperature :math:`T` corresponds to a reorganisation energy
:math:`\lambda = \sigma^2/2kT`. For holes the energy of the carrier in a
level :math:`\varepsilon` is :math:`-\varepsilon`, and detailed balance
refers to these carrier energies.

The parameter :math:`\kappa = \sigma\tau/\hbar` separates two regimes
[Kubo:1954]_. For :math:`\kappa \ll 1` (fast modulation) the fluctuation is
averaged during an electronic period: a level is broadened into a
Lorentzian of half width :math:`\sigma^2\tau/\hbar`, and the bath acts in a
Markovian way. For :math:`\kappa \gg 1` (slow modulation) it acts as a
slowly varying, nearly static disorder of width :math:`\sigma`.

Site-energy baths
=================

Fluctuations of the site energies are diagonal in the (orthogonalised)
basis, :math:`A_\beta = \sum_k a_{\beta k} |k\rangle\langle k|`. Two choices
of the amplitudes are implemented:

* one bath per basis state, :math:`A_k = |k\rangle\langle k|`; a triplet
  pair has :math:`a = \sqrt2` (the energies of two triplets fluctuate,
  variance :math:`2\sigma^2`);
* one bath per molecule, shared by all its states, a CT state with
  :math:`1/\sqrt2` on both molecules (variance :math:`\sigma^2`, correlated
  with both), a triplet pair with 1 on both.

With per-bath parameters each :math:`\beta` has its own :math:`\sigma_\beta`
and :math:`\tau_\beta`.

Coupling fluctuations
=====================

Intermolecular motion changes the couplings and overlaps of a pair
together. One coordinate :math:`x_p` per pair scales all of them,
:math:`H_p \to (1 + s x_p) H_p`, :math:`S_p \to (1 + s x_p) S_p`. To first
order in the overlap the change of :math:`\tilde H` is

.. math::

   \delta\tilde H = s\, x_p\, S^{-1/2} K_p S^{-1/2}, \qquad
   (K_p)_{ab} = (H_p)_{ab} - \tfrac12 (H_{aa} + H_{bb})\, (S_p)_{ab} ,

i.e. the effective couplings of the pair fluctuate in proportion; for an
isolated pair this scales the orthogonalised coupling exactly. Here
:math:`H_p, S_p` are all off-diagonal elements the pair contributes (its
FE-FE, FE-CT, CT-CT and CT-TT elements, folded couplings and triplet hops).
These operators are not diagonal in the basis. Slow fluctuations of the
couplings by a sizeable fraction of their value localise the electronic
states transiently, which limits transport in many organic crystals
[Troisi:2006]_, [Fratini:2016]_.


Equations of motion
*******************

All propagators work with the density matrix :math:`\tilde\rho` in the
orthogonalised basis.

Coherent evolution
==================

Without bath,
:math:`\tilde\rho(t) = e^{-i\tilde Ht/\hbar}\, \tilde\rho(0)\,
e^{i\tilde Ht/\hbar}`, evaluated in the eigenbasis of :math:`\tilde H`.

Stochastic Schrödinger equation
===============================

The bath is replaced by classical fluctuations: each realisation :math:`r`
of the OU processes :math:`x^{(r)}_\beta(t)` gives a Hamiltonian
:math:`\tilde H + \sum_\beta x^{(r)}_\beta(t) A_\beta` and a pure state

.. math::

   i\hbar\, \partial_t |\psi^{(r)}\rangle
   = \Big[\tilde H + \sum_\beta x^{(r)}_\beta(t) A_\beta\Big]
   |\psi^{(r)}\rangle, \qquad
   \tilde\rho(t) = \frac1N \sum_r |\psi^{(r)}(t)\rangle\langle\psi^{(r)}(t)| .

The OU processes are sampled exactly on the time grid,
:math:`x_{n+1} = x_n e^{-\Delta t/\tau}
+ \sigma \sqrt{1 - e^{-2\Delta t/\tau}}\, \eta_n` with standard normal
:math:`\eta_n`, and held constant over a step, over which the state is
propagated exactly; this requires :math:`\Delta t \ll \tau`. The method
holds for any strength and speed of the fluctuations and includes coupling
fluctuations, but classical noise carries no detailed balance: it drives the
populations towards equal weights, the infinite-temperature limit. For
white noise (:math:`\tau \to 0` at fixed :math:`\sigma^2\tau`) on
independent sites it becomes the Haken-Strobl-Reineker model
[Haken:1973]_, in which the coherence between two sites decays with rate
:math:`2\sigma^2\tau/\hbar^2`; for static noise (:math:`\tau \to \infty`)
it is the average over static disorder.

Redfield equation
=================

For weak system-bath coupling, second-order perturbation theory in
:math:`A_\beta \otimes B_\beta` and a bath much faster than the system
dynamics (Born-Markov approximation) give the Redfield equation
[Redfield:1957]_, [Breuer:2002]_, [May:2011]_,

.. math::

   \partial_t \tilde\rho = -\frac{i}{\hbar} [\tilde H, \tilde\rho]
   + \sum_\beta \left( \Lambda_\beta \tilde\rho A_\beta
   - A_\beta \Lambda_\beta \tilde\rho + \mathrm{h.c.} \right),
   \qquad
   \Lambda_\beta = \sum_{a,b} \frac{C_\beta(\omega_{ba})}{2\hbar^2}\,
   (A_\beta)_{ab}\, |a\rangle\langle b| ,

with eigenstates :math:`|a\rangle` of :math:`\tilde H`,
:math:`\hbar\omega_{ba} = E_b - E_a` and the imaginary part of the bath
response (Lamb shift) neglected. The populations of the eigenstates change
with the rates

.. math::

   k_{b\to a} = \frac{1}{\hbar^2} \sum_\beta |(A_\beta)_{ab}|^2\,
   C_\beta(\omega_{ba}) ,

which obey detailed balance, :math:`k_{a\to b}/k_{b\to a} =
e^{-\beta(E_b - E_a)}`, so that the populations relax towards the thermal
state; coherences dephase with :math:`C(0)`. The equation also couples
populations to coherences and keeps the coherences between eigenstates
that a local excitation consists of: an excitation that starts on one
molecule spreads with the coherent dynamics and then diffuses. The
stationary state agrees with the Gibbs state to second order in the bath
coupling. Positivity of :math:`\tilde\rho` is not guaranteed; small
negative eigenvalues signal that the bath is too strong for second order.

For baths diagonal in the basis the dissipator is evaluated without
building the superoperator: with :math:`D_k = \mathrm{diag}(U_{k\cdot})`
and the eigenvectors :math:`U`, each bath is
:math:`\Lambda_\beta = \sum_k a_{\beta k}\, U D_k G_\beta D_k U^T`,
:math:`(G_\beta)_{ab} = C_\beta(\omega_{ba})/2\hbar^2`, and both
:math:`\sum_\beta A_\beta\Lambda_\beta` and
:math:`\sum_\beta \Lambda_\beta \tilde\rho A_\beta` reduce to a few matrix
products, :math:`O(N^3)` per evaluation for :math:`N` basis states. Baths
with the same correlation time share :math:`G`.

Secular approximation (Davies)
==============================

If the level spacings are large compared with all rates, terms that
oscillate with :math:`\omega_{ab} - \omega_{cd} \ne 0` average out and the
populations decouple from the coherences (secular approximation; Davies
generator [Davies:1974]_). The result is a Pauli master equation with the
rates :math:`k_{b\to a}` for the populations and independent decay of the
coherences; it keeps :math:`\tilde\rho` positive and has the Gibbs state as
stationary state. Levels closer than a threshold are treated together.

The condition fails for extended systems: :math:`N` levels in a band of
width :math:`W` are spaced by about :math:`W/N`, soon below
:math:`\hbar \times` the dephasing rate. The secular equation then removes
the coherences between eigenstates within the dephasing time, and an
excitation that starts on one molecule,
:math:`\tilde\rho = |k\rangle\langle k|`, becomes
:math:`\sum_a |\langle a|k\rangle|^2\, |a\rangle\langle a|`, spread over the
full extent of the eigenstates, faster than any coherent motion allows.
The ratio :math:`\hbar\Gamma_a / \Delta E_a` of the total rate of
eigenstate :math:`a` to its distance from the nearest other level measures
the violation.

Validity of the master equations
================================

Both master equations require

* a fast bath, :math:`\kappa = \sigma\tau/\hbar < 1`: the fluctuations are
  averaged on the time scale of the system dynamics (Markov);
* weak coupling, :math:`\lambda = \sigma^2/2kT` small against the
  electronic couplings: the eigenstates of :math:`\tilde H` are only
  weakly perturbed by the bath (Born).

They describe one-quantum (one-phonon) processes of the bath: an energy
:math:`\hbar\omega` exchanged with the bath must lie in its spectrum. For
the OU spectrum relaxation over gaps much larger than :math:`\hbar/\tau`
is suppressed, and dressing of the states by the bath (polaron band
narrowing) is not included. For strong coupling to the nuclei
(:math:`\lambda` larger than the couplings) the excitations localise and
move by thermally activated hops, described by Marcus rates
(:doc:`transport_theory`).


Observables
***********

Populations
===========

The weight of basis state :math:`i` in a (non-orthogonal) state :math:`c`
is the Mulliken weight [Mulliken:1955]_ :math:`w_i = \mathrm{Re}\,
[c_i^* (S c)_i]`, for a density matrix in the orthogonalised basis
:math:`w_i = \mathrm{Re}\,[S^{1/2} \tilde\rho\, S^{-1/2}]_{ii}`; the
weights add up to one. The population of a molecule is the sum of the
weights of its states plus half the weights of the CT and triplet-pair
states it takes part in. The inverse participation ratio
:math:`1/\sum_i w_i^2` counts the basis states a state extends over, the
purity :math:`\mathrm{Tr}\,\tilde\rho^2` (between :math:`1/N` and 1) and
the von Neumann entropy :math:`-\mathrm{Tr}\,\tilde\rho\ln\tilde\rho`
measure the loss of coherence.

Spread, diffusion and mobility
==============================

With molecular positions :math:`\mathbf r_f` and populations :math:`P_f`,
the spread of the excitation is described by the covariance

.. math::

   T = \sum_f P_f\, \mathbf r_f \mathbf r_f^T - \mathbf m \mathbf m^T,
   \qquad \mathbf m = \sum_f P_f \mathbf r_f ,

with :math:`\mathrm{Tr}\,T = \langle r^2\rangle - \langle r\rangle^2` and
:math:`\langle \Delta x^2\rangle = u^T T u` along a unit vector :math:`u`.
For the stochastic propagation :math:`P_f` is the average over the
realisations; the mean spread of the single wave packets is smaller by the
variance of their centres.

The time dependence of the spread characterises the transport. With the
local exponent and the time-dependent diffusivity,

.. math::

   \alpha(t) = \frac{\mathrm d \ln \langle \Delta x^2\rangle}
   {\mathrm d \ln t}, \qquad
   D(t) = \frac12 \frac{\mathrm d \langle \Delta x^2\rangle}{\mathrm d t}
   = \int_0^t \langle v(t') v(0)\rangle\, \mathrm dt' ,

coherent motion gives :math:`\alpha = 2` and :math:`D(t)` growing linearly
(ballistic), diffusion :math:`\alpha = 1` and constant :math:`D`, trapping
in disorder or a carrier relaxing towards the bottom of its band
:math:`\alpha < 1` and decreasing :math:`D(t)`, localisation
:math:`\alpha \to 0`. Transient localisation by slow coupling fluctuations
shows as a slowdown on the time scale of the fluctuations before diffusion
sets in. :math:`D(t)` is the integral of the velocity autocorrelation; its
Fourier transform gives the frequency-dependent mobility probed by THz
experiments. Where :math:`D(t)` reaches a plateau, before the excitation
reaches the boundaries of the system,

.. math::

   \langle \Delta x^2 \rangle \simeq 2 D_x t, \qquad
   \mu_x = \frac{e D_x}{kT}

(Einstein relation, for a single carrier near equilibrium). Without a
plateau the diffusion coefficient depends on time, and the regime, not a
single number, is the result.
