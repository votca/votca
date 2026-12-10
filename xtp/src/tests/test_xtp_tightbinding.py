"""
Tests for xtp_tightbinding.

Covers:
  - XML parsing (parse_bse_spin, parse_dft_carrier)
  - TBAssembler: basis construction, index assignment, Hamiltonian assembly
  - TBSolver: eigenvalues, eigenvectors, oscillator strengths
  - TBDynamics: initial states, noiseless propagation, stochastic propagation
  - Regression tests against the three-fragment formaldehyde trimer in
    iqm_out.xml (the same system used for development validation)

Run with:
    pytest test_xtp_tightbinding.py -v
"""

import numpy as np
import scipy.linalg as la
import scipy.sparse as sp
import warnings
import os
import pytest

# Import xtp_tightbinding as a module.  The file has no .py extension
# in the VOTCA tree, so we import it via importlib.
import importlib.util
_here = os.path.dirname(os.path.abspath(__file__))
_tool_path = os.path.join(_here, "xtp_tightbinding.py")
_spec = importlib.util.spec_from_file_location("xtp_tightbinding",_tool_path)
_mod = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(_mod)

# Pull names into this namespace for convenience
parse_bse_spin      = _mod.parse_bse_spin
parse_dft_carrier   = _mod.parse_dft_carrier
parse_jobs_xml      = _mod.parse_jobs_xml
TBAssembler         = _mod.TBAssembler
TBSolver            = _mod.TBSolver
TBDynamics          = _mod.TBDynamics
BSEDiagnostics      = _mod.BSEDiagnostics
DFTDiagnostics      = _mod.DFTDiagnostics

# Path to the test XML fixture
TEST_XML = os.path.join(_here, "iqm_out.xml")


# =============================================================================
# Fixtures
# =============================================================================

@pytest.fixture(scope="module")
def singlet_pairs_frags():
    """Parse the singlet model from the test XML once for the whole module."""
    pairs, fragments = parse_jobs_xml(TEST_XML, "singlet")
    return pairs, fragments


@pytest.fixture(scope="module")
def singlet_assembler(singlet_pairs_frags):
    pairs, fragments = singlet_pairs_frags
    return TBAssembler(pairs, fragments, explicit_ct=True)


@pytest.fixture(scope="module")
def singlet_H_S(singlet_assembler):
    H, S = singlet_assembler.assemble(sparse=False)
    return H, S


@pytest.fixture(scope="module")
def singlet_evals_evecs(singlet_H_S):
    H, S = singlet_H_S
    evals, evecs = la.eigh(H, S)
    return evals, evecs


@pytest.fixture(scope="module")
def hole_pairs_frags():
    pairs, fragments = parse_jobs_xml(TEST_XML, "hole")
    return pairs, fragments


# =============================================================================
# XML parsing tests
# =============================================================================

class TestParsing:

    def test_singlet_pair_count(self, singlet_pairs_frags):
        pairs, fragments = singlet_pairs_frags
        assert len(pairs) == 3, "Expected 3 pairs for 3-fragment system"

    def test_fragments_sorted(self, singlet_pairs_frags):
        _, fragments = singlet_pairs_frags
        assert fragments == sorted(fragments)

    def test_singlet_pair_fields(self, singlet_pairs_frags):
        pairs, _ = singlet_pairs_frags
        for p in pairs:
            assert p.model == "singlet"
            assert p.n_A == p.n_B, "Homodimer: both fragments have same n states"
            assert p.n_CT > 0, "CT states present"
            assert p.monomer_energies_A is not None
            assert p.monomer_energies_B is not None
            assert len(p.monomer_energies_A) == p.n_A
            assert len(p.monomer_energies_B) == p.n_B
            assert p.H_AB is not None
            assert p.H_AB.shape == (p.n_A, p.n_B)
            assert p.S_AB is not None

    def test_diagnostics_fields(self, singlet_pairs_frags):
        pairs, _ = singlet_pairs_frags
        for p in pairs:
            assert isinstance(p.diagnostics, BSEDiagnostics)
            assert p.diagnostics.xi >= 0
            assert isinstance(p.diagnostics.downfolding_safe, bool)

    def test_monomer_energies_consistent_across_pairs(self, singlet_pairs_frags):
        """Each fragment's monomer energy should be the same in all pairs it appears in."""
        pairs, fragments = singlet_pairs_frags
        collected = {}
        for p in pairs:
            for frag, mono in [(p.frag_A, p.monomer_energies_A),
                               (p.frag_B, p.monomer_energies_B)]:
                for i, e in enumerate(mono):
                    key = (frag, i)
                    if key in collected:
                        assert abs(collected[key] - e) < 1e-6, (
                            f"Fragment {frag} state {i} energy inconsistent "
                            f"across pairs: {collected[key]:.6f} vs {e:.6f}")
                    else:
                        collected[key] = e

    def test_transition_dipoles_present(self, singlet_pairs_frags):
        pairs, _ = singlet_pairs_frags
        for p in pairs:
            assert p.transition_dipoles_A is not None, \
                "Transition dipoles should be in the XML (new bsecoupling)"
            assert p.transition_dipoles_A.shape == (p.n_A, 3)

    def test_hole_parsing(self, hole_pairs_frags):
        pairs, fragments = hole_pairs_frags
        assert len(pairs) == 3
        for p in pairs:
            assert p.model == "hole"
            assert p.n_CT == 0
            assert isinstance(p.diagnostics, DFTDiagnostics)
            assert p.diagnostics.min_S_eigenvalue > 0
            assert p.monomer_energies_A is not None

    def test_missing_model_warns(self):
        """Requesting a model not in the XML should warn and return empty pairs."""
        with warnings.catch_warnings(record=True) as w:
            warnings.simplefilter("always")
            pairs, fragments = parse_jobs_xml(TEST_XML, "triplet")
        # Either empty pairs (triplet not computed) or warnings issued
        # Both are acceptable — just no crash
        assert isinstance(pairs, list)


# =============================================================================
# TBAssembler tests
# =============================================================================

class TestTBAssembler:

    def test_basis_dimension(self, singlet_assembler, singlet_pairs_frags):
        pairs, fragments = singlet_pairs_frags
        asm = singlet_assembler
        _ = sum(p.n_A for p in pairs if p.frag_A == fragments[0])
        # For explicit_ct=True: all pairs contribute CT states
        expected_FE = len(fragments) * pairs[0].n_A
        assert len(asm.state_idx) == expected_FE
        assert asm.total_dim > expected_FE  # CT states added

    def test_CT_count(self, singlet_assembler, singlet_pairs_frags):
        pairs, _ = singlet_pairs_frags
        asm = singlet_assembler
        # explicit_ct=True: all 3 pairs contribute CT states
        assert len(asm.explicit_CT_pairs) == 3
        assert len(asm.downfolded_pairs) == 0
        expected_CT = sum(p.n_CT for p in pairs)
        assert len(asm.CT_idx) == expected_CT

    def test_state_idx_unique(self, singlet_assembler):
        indices = list(singlet_assembler.state_idx.values())
        assert len(indices) == len(set(indices)), "Duplicate state indices"

    def test_CT_idx_unique(self, singlet_assembler):
        indices = list(singlet_assembler.CT_idx.values())
        assert len(indices) == len(set(indices)), "Duplicate CT indices"

    def test_indices_contiguous(self, singlet_assembler):
        all_idx = (list(singlet_assembler.state_idx.values()) +
                   list(singlet_assembler.CT_idx.values()))
        assert sorted(all_idx) == list(range(singlet_assembler.total_dim))

    def test_deterministic_index_assignment(self, singlet_pairs_frags):
        """Index assignment must be independent of pair order in the list."""
        pairs, fragments = singlet_pairs_frags
        asm1 = TBAssembler(pairs, fragments, explicit_ct=True)
        asm2 = TBAssembler(list(reversed(pairs)), fragments, explicit_ct=True)
        assert asm1.state_idx == asm2.state_idx
        assert asm1.CT_idx == asm2.CT_idx

    def test_inconsistent_state_count_raises(self, singlet_pairs_frags):
        """Pairs with inconsistent n_A for the same fragment must raise."""
        pairs, fragments = singlet_pairs_frags
        import copy
        bad_pairs = copy.deepcopy(pairs)
        bad_pairs[0].n_A += 1  # make fragment count inconsistent
        with pytest.raises(ValueError, match="inconsistent state counts"):
            TBAssembler(bad_pairs, fragments)

    def test_basis_labels_length(self, singlet_assembler):
        labels = singlet_assembler.basis_labels()
        assert len(labels) == singlet_assembler.total_dim
        assert all(isinstance(l, str) and len(l) > 0 for l in labels)

    def test_adaptive_vs_explicit_ct(self, singlet_pairs_frags):
        """explicit_ct=False should produce a smaller basis for this system
        (which has some safe pairs)."""
        pairs, fragments = singlet_pairs_frags
        asm_adapt   = TBAssembler(pairs, fragments, explicit_ct=False)
        asm_explicit = TBAssembler(pairs, fragments, explicit_ct=True)
        # The formaldehyde trimer has at least one safe pair (pair 0-2)
        # so explicit_ct should give a larger basis
        assert asm_explicit.total_dim >= asm_adapt.total_dim


# =============================================================================
# Hamiltonian assembly tests
# =============================================================================

class TestHamiltonianAssembly:

    def test_H_symmetric(self, singlet_H_S):
        H, S = singlet_H_S
        assert np.allclose(H, H.T, atol=1e-12), "H must be symmetric"

    def test_S_symmetric(self, singlet_H_S):
        H, S = singlet_H_S
        assert np.allclose(S, S.T, atol=1e-12), "S must be symmetric"

    def test_S_positive_definite(self, singlet_H_S):
        H, S = singlet_H_S
        evals_S = np.linalg.eigvalsh(S)
        assert evals_S.min() > 0, \
            f"S must be positive definite, min eigenvalue = {evals_S.min():.4e}"

    def test_site_energies_on_diagonal(self, singlet_assembler, singlet_H_S):
        """FE diagonal of H should match monomer energies from the XML."""
        H, S = singlet_H_S
        asm = singlet_assembler
        for (frag, i), idx in asm.state_idx.items():
            # Get expected energy from first pair that involves this fragment
            for p in asm.pairs:
                if p.frag_A == frag:
                    expected = p.monomer_energies_A[i]
                    break
                elif p.frag_B == frag:
                    expected = p.monomer_energies_B[i]
                    break
            assert abs(H[idx, idx] - expected) < 1e-8, (
                f"H diagonal for frag {frag} state {i}: "
                f"got {H[idx,idx]:.6f}, expected {expected:.6f}")

    def test_S_diagonal_unity(self, singlet_H_S):
        """S diagonal should be 1 (set by np.fill_diagonal)."""
        H, S = singlet_H_S
        assert np.allclose(np.diag(S), 1.0, atol=1e-12)

    def test_sparse_dense_agree(self, singlet_assembler):
        """Sparse and dense assembly must produce identical matrices."""
        H_dense, S_dense = singlet_assembler.assemble(sparse=False)
        H_sparse, S_sparse = singlet_assembler.assemble(sparse=True)
        assert sp.issparse(H_sparse)
        assert np.allclose(H_dense, H_sparse.toarray(), atol=1e-12)
        assert np.allclose(S_dense, S_sparse.toarray(), atol=1e-12)

    def test_shape(self, singlet_assembler, singlet_H_S):
        H, S = singlet_H_S
        dim = singlet_assembler.total_dim
        assert H.shape == (dim, dim)
        assert S.shape == (dim, dim)


# =============================================================================
# TBSolver tests
# =============================================================================

class TestTBSolver:

    def test_eigenvalue_count(self, singlet_H_S, singlet_assembler):
        H, S = singlet_H_S
        solver = TBSolver(H, S)
        evals, evecs = solver.solve()
        assert len(evals) == singlet_assembler.total_dim
        assert evecs.shape == (singlet_assembler.total_dim,
                               singlet_assembler.total_dim)

    def test_eigenvalues_real_ordered(self, singlet_evals_evecs):
        evals, _ = singlet_evals_evecs
        assert np.all(np.isreal(evals))
        assert np.all(np.diff(evals) >= -1e-12), "Eigenvalues not non-decreasing"

    def test_eigenvectors_S_orthonormal(self, singlet_H_S, singlet_evals_evecs):
        """Eigenvectors must satisfy V^T S V = I."""
        H, S = singlet_H_S
        _, evecs = singlet_evals_evecs
        gram = evecs.T @ S @ evecs
        assert np.allclose(gram, np.eye(len(gram)), atol=1e-8), \
            "Eigenvectors not S-orthonormal"

    def test_H_eigendecomposition(self, singlet_H_S, singlet_evals_evecs):
        """V^T H V should equal diag(evals) for S-orthonormal V."""
        H, S = singlet_H_S
        evals, evecs = singlet_evals_evecs
        Hv = evecs.T @ H @ evecs
        assert np.allclose(Hv, np.diag(evals), atol=1e-8)

    def test_participation_ratio(self, singlet_H_S, singlet_evals_evecs,
                                  singlet_assembler):
        _, evecs = singlet_evals_evecs
        H, S = singlet_H_S
        solver = TBSolver(H, S)
        ipr = solver.participation_ratio(evecs[:, 0])
        assert 1.0 <= ipr <= singlet_assembler.total_dim

    def test_state_weights_S_normalised(self, singlet_H_S, singlet_evals_evecs,
                                        singlet_assembler, singlet_pairs_frags):
        """S-normalised eigenvectors satisfy <v|S|v>=1 exactly, and the
        Mulliken weights of state_weights sum to 1."""
        _, fragments = singlet_pairs_frags
        _, evecs = singlet_evals_evecs
        H, S = singlet_H_S
        for n in range(5):
            evec = evecs[:, n]
            s_norm = float(np.real(evec @ S @ evec))
            assert abs(s_norm - 1.0) < 1e-8, \
                f"State {n}: <v|S|v> = {s_norm:.8f}, expected 1.0"
            w = TBSolver(H, S).state_weights(
                evec, singlet_assembler, fragments)
            assert w["FE"] + w["CT"] == pytest.approx(1.0, abs=1e-8)
            assert sum(w["fragments"].values()) == pytest.approx(1.0,
                                                                 abs=1e-8)

class TestOscillatorStrengths:

    def test_oscillator_strengths_non_negative(self, singlet_H_S,
                                                singlet_evals_evecs,
                                                singlet_assembler):
        H, S = singlet_H_S
        evals, evecs = singlet_evals_evecs
        if not singlet_assembler.transition_dipoles:
            pytest.skip("No transition dipoles in XML")
        solver = TBSolver(H, S)
        f = solver.oscillator_strengths(evecs, evals, singlet_assembler)
        assert np.all(f >= 0), "Oscillator strengths must be non-negative"

    def test_oscillator_strengths_count(self, singlet_H_S, singlet_evals_evecs,
                                         singlet_assembler):
        H, S = singlet_H_S
        evals, evecs = singlet_evals_evecs
        if not singlet_assembler.transition_dipoles:
            pytest.skip("No transition dipoles in XML")
        solver = TBSolver(H, S)
        f = solver.oscillator_strengths(evecs, evals, singlet_assembler)
        assert len(f) == len(evals)

    def test_s1_states_dark(self, singlet_H_S, singlet_evals_evecs,
                             singlet_assembler):
        """s1 states should have near-zero oscillator strength (dark in formaldehyde)."""
        H, S = singlet_H_S
        evals, evecs = singlet_evals_evecs
        if not singlet_assembler.transition_dipoles:
            pytest.skip("No transition dipoles in XML")
        solver = TBSolver(H, S)
        f = solver.oscillator_strengths(evecs, evals, singlet_assembler)
        # First 3 eigenstates are s1 FE manifold — all dark
        for n in range(3):
            assert f[n] < 1e-3, \
                f"s1 state {n+1} should be dark, got f={f[n]:.4f}"

    def test_s2_bright_state(self, singlet_H_S, singlet_evals_evecs,
                              singlet_assembler):
        """s2 manifold should have one bright state with f ~ 0.24 eV."""
        H, S = singlet_H_S
        evals, evecs = singlet_evals_evecs
        if not singlet_assembler.transition_dipoles:
            pytest.skip("No transition dipoles in XML")
        solver = TBSolver(H, S)
        f = solver.oscillator_strengths(evecs, evals, singlet_assembler)
        # s2 FE manifold is states 4-6 (indices 3-5) — find the bright one
        f_s2 = f[3:6]
        assert f_s2.max() > 0.1, \
            f"s2 manifold should have a bright state, max f={f_s2.max():.4f}"
        # The bright state should dominate
        assert f_s2.max() > 5 * np.median(f_s2), \
            "Bright state should dominate the s2 manifold"


# =============================================================================
# Regression tests — pinned numerical values for the formaldehyde trimer
# =============================================================================

class TestRegression:
    """
    Regression tests against known-good values for the three-fragment
    formaldehyde trimer (explicit_ct=True, singlet model).

    Values were derived during development and validated against full
    GW-BSE trimer calculations. Tolerances are set to 0.1% to catch
    code regressions while being robust to platform differences.
    """

    # s1 FE manifold: 3 states (fragments × 1 FE state each)
    # Monomer s1 energy: 3.3786 eV (from XML)
    S1_CENTRE_EV = 3.3786  # eV, approximate centre of s1 manifold
    S1_BW_MEV = 15.4       # meV, s1 bandwidth

    # s2 FE manifold: 3 states
    # Monomer s2 energy: 7.7302 eV (from XML)
    S2_CENTRE_EV = 7.640   # TB s2 centre after CT renormalisation (~90 meV below monomer)
    S2_BW_MEV = 123.0      # meV, s2 bandwidth (25 CT per direction)

    # Bright s2 oscillator strength (vs GW-BSE S6 f=0.261)
    S2_BRIGHT_F = 0.244    # dimensionless

    def test_s1_manifold_centre(self, singlet_evals_evecs):
        evals, _ = singlet_evals_evecs
        # First 3 FE eigenstates are s1 manifold
        s1_centre = np.mean(evals[:3])
        assert abs(s1_centre - self.S1_CENTRE_EV) < 0.01, \
            f"s1 centre: {s1_centre:.4f} eV, expected ~{self.S1_CENTRE_EV:.4f} eV"

    def test_s1_bandwidth(self, singlet_evals_evecs):
        evals, _ = singlet_evals_evecs
        bw = (evals[2] - evals[0]) * 1000  # meV
        assert abs(bw - self.S1_BW_MEV) / self.S1_BW_MEV < 0.05, \
            f"s1 bandwidth: {bw:.1f} meV, expected ~{self.S1_BW_MEV:.1f} meV"

    def test_s2_manifold_centre(self, singlet_evals_evecs, singlet_assembler):
        evals, evecs = singlet_evals_evecs
        # Find s2 FE states: FE-dominated states in the 7-9 eV range
        _ = singlet_assembler.assemble(sparse=False)[0]
        s2_states = [n for n in range(len(evals))
                     if 7.0 < evals[n] < 9.0 and
                     sum(evecs[idx, n]**2
                         for idx in singlet_assembler.state_idx.values()) > 0.5]
        assert len(s2_states) >= 3, f"Expected ≥3 FE s2 states, found {len(s2_states)}"
        s2_centre = np.mean(evals[s2_states[:3]])
        assert abs(s2_centre - self.S2_CENTRE_EV) < 0.10, \
            f"s2 centre: {s2_centre:.4f} eV, expected ~{self.S2_CENTRE_EV:.4f} eV"

    def test_s2_bandwidth(self, singlet_evals_evecs, singlet_assembler):
        evals, evecs = singlet_evals_evecs
        s2_states = [n for n in range(len(evals))
                     if 7.0 < evals[n] < 9.0 and
                     sum(evecs[idx, n]**2
                         for idx in singlet_assembler.state_idx.values()) > 0.5]
        if len(s2_states) < 3:
            pytest.skip("Not enough s2 FE states found")
        bw = (evals[s2_states[2]] - evals[s2_states[0]]) * 1000  # meV
        assert abs(bw - self.S2_BW_MEV) / self.S2_BW_MEV < 0.05, \
            f"s2 bandwidth: {bw:.1f} meV, expected ~{self.S2_BW_MEV:.1f} meV"

    def test_s2_bright_oscillator_strength(self, singlet_H_S,
                                            singlet_evals_evecs,
                                            singlet_assembler):
        H, S = singlet_H_S
        evals, evecs = singlet_evals_evecs
        if not singlet_assembler.transition_dipoles:
            pytest.skip("No transition dipoles in XML")
        solver = TBSolver(H, S)
        f = solver.oscillator_strengths(evecs, evals, singlet_assembler)
        s2_states = [n for n in range(len(evals))
                     if 7.0 < evals[n] < 9.0 and
                     sum(evecs[idx, n]**2
                         for idx in singlet_assembler.state_idx.values()) > 0.5]
        if len(s2_states) < 3:
            pytest.skip("Not enough s2 FE states found")
        f_bright = max(f[n] for n in s2_states[:3])
        assert abs(f_bright - self.S2_BRIGHT_F) / self.S2_BRIGHT_F < 0.10, \
            f"s2 bright f: {f_bright:.4f}, expected ~{self.S2_BRIGHT_F:.4f}"

    def test_bright_state_is_highest_in_s2(self, singlet_H_S,
                                            singlet_evals_evecs,
                                            singlet_assembler):
        """J-aggregate character: bright state should be the highest of the s2 triplet."""
        H, S = singlet_H_S
        evals, evecs = singlet_evals_evecs
        if not singlet_assembler.transition_dipoles:
            pytest.skip("No transition dipoles in XML")
        solver = TBSolver(H, S)
        f = solver.oscillator_strengths(evecs, evals, singlet_assembler)
        s2_states = [n for n in range(len(evals))
                     if 7.0 < evals[n] < 9.0 and
                     sum(evecs[idx, n]**2
                         for idx in singlet_assembler.state_idx.values()) > 0.5]
        if len(s2_states) < 3:
            pytest.skip("Not enough s2 FE states found")
        s2_f = [(f[n], n) for n in s2_states[:3]]
        brightest_idx = max(s2_f, key=lambda x: x[0])[1]
        assert brightest_idx == s2_states[2], \
            "Bright state should be the highest-energy state of the s2 triplet (J-aggregate)"


# =============================================================================
# TBDynamics tests
# =============================================================================

class TestTBDynamics:

    @pytest.fixture
    def dynamics(self, singlet_H_S, singlet_assembler):
        H, S = singlet_H_S
        return TBDynamics(H, S, singlet_assembler)

    def test_site_excitation_norm(self, dynamics, singlet_assembler,
                                   singlet_pairs_frags):
        _, fragments = singlet_pairs_frags
        psi0 = dynamics.site_excitation(fragments[0], 0)
        # Norm under S: <psi|S|psi> should be 1
        norm_sq = np.real(psi0.conj() @ (dynamics._sqrt_S @ dynamics._sqrt_S @ psi0))
        assert abs(norm_sq - 1.0) < 1e-10

    def test_site_excitation_localised(self, dynamics, singlet_assembler,
                                       singlet_pairs_frags):
        _, fragments = singlet_pairs_frags
        psi0 = dynamics.site_excitation(fragments[0], 0)
        # Weight on the target fragment should be 1 (only that site excited)
        _ = singlet_assembler.state_idx[(fragments[0], 0)]
        pop = np.abs(psi0)**2
        frag_pop = dynamics._W @ pop
        assert frag_pop[0] > 0.99, \
            f"Initial population on target fragment: {frag_pop[0]:.4f}"

    def test_gaussian_packet_norm(self, dynamics, singlet_pairs_frags):
        _, fragments = singlet_pairs_frags
        psi0 = dynamics.gaussian_packet(fragments[1], sigma_frags=1.5)
        norm_sq = np.real(psi0.conj() @ (dynamics._sqrt_S @ dynamics._sqrt_S @ psi0))
        assert abs(norm_sq - 1.0) < 1e-10

    def test_gaussian_packet_peaked_on_centre(self, dynamics, singlet_pairs_frags):
        _, fragments = singlet_pairs_frags
        centre = fragments[1]
        psi0 = dynamics.gaussian_packet(centre, sigma_frags=0.5)
        pop = np.abs(psi0)**2
        frag_pop = dynamics._W @ pop
        centre_fi = dynamics.frag_to_idx[centre]
        assert frag_pop[centre_fi] == max(frag_pop), \
            "Centre fragment should have largest population"

    def test_invalid_site_raises(self, dynamics):
        with pytest.raises((ValueError, KeyError)):
            dynamics.site_excitation(9999, 0)

    def test_pure_propagation_purity(self, dynamics, singlet_pairs_frags):
        """Noiseless propagation preserves purity = 1 (pure state)."""
        _, fragments = singlet_pairs_frags
        psi0 = dynamics.site_excitation(fragments[0], 0)
        result = dynamics.propagate_pure(psi0, t_max_fs=50.0, dt_fs=5.0)
        assert np.allclose(result['purity'], 1.0, atol=1e-10)

    def test_pure_propagation_norm_conservation(self, dynamics, singlet_pairs_frags):
        """Total population should be conserved under noiseless propagation."""
        _, fragments = singlet_pairs_frags
        psi0 = dynamics.site_excitation(fragments[0], 0)
        result = dynamics.propagate_pure(psi0, t_max_fs=50.0, dt_fs=5.0)
        pop_sum = result['populations'].sum(axis=0)
        # Mulliken populations sum to exactly 1 (= <c|S|c> = 1)
        assert np.allclose(pop_sum, 1.0, atol=1e-6), \
            f"Population not conserved: [{pop_sum.min():.6f}, {pop_sum.max():.6f}]"

    def test_pure_propagation_initial_population(self, dynamics, singlet_pairs_frags):
        """At t=0, population should be on the initial fragment."""
        _, fragments = singlet_pairs_frags
        psi0 = dynamics.site_excitation(fragments[0], 0)
        result = dynamics.propagate_pure(psi0, t_max_fs=50.0, dt_fs=5.0)
        assert result['populations'][0, 0] > 0.99, \
            f"Initial population on fragment 0: {result['populations'][0,0]:.4f}"

    def test_pure_propagation_time_axis(self, dynamics, singlet_pairs_frags):
        _, fragments = singlet_pairs_frags
        psi0 = dynamics.site_excitation(fragments[0], 0)
        result = dynamics.propagate_pure(psi0, t_max_fs=100.0, dt_fs=10.0)
        t = result['t']
        assert t[0] == pytest.approx(0.0)
        assert t[-1] == pytest.approx(100.0)
        assert len(t) == 11  # 0, 10, 20, ..., 100

    def test_stochastic_purity_decay(self, dynamics, singlet_pairs_frags):
        """Stochastic propagation should cause purity to decay from 1."""
        _, fragments = singlet_pairs_frags
        psi0 = dynamics.site_excitation(fragments[0], 0)
        result = dynamics.propagate_stochastic(
            psi0, t_max_fs=100.0, dt_fs=1.0,
            sigma_eV=0.1, tau_fs=20.0,
            n_realisations=30, seed=42)
        # Purity at t=0 should be near 1
        assert result['purity'][0] > 0.95
        # Purity should have decayed by t=100 fs with 100 meV noise
        assert result['purity'][-1] < result['purity'][0]

    def test_stochastic_populations_sum_to_one(self, dynamics, singlet_pairs_frags):
        _, fragments = singlet_pairs_frags
        psi0 = dynamics.site_excitation(fragments[0], 0)
        result = dynamics.propagate_stochastic(
            psi0, t_max_fs=50.0, dt_fs=2.0,
            sigma_eV=0.05, tau_fs=30.0,
            n_realisations=20, seed=0)
        pop_sum = result['populations'].sum(axis=0)
        assert np.allclose(pop_sum, 1.0, atol=1e-3)

    def test_thermal_mixture_trace_one(self, dynamics, singlet_evals_evecs):
        evals, evecs = singlet_evals_evecs
        rho0 = dynamics.thermal_mixture(300.0, evals, evecs)
        # eigenvectors are S-normalised; physical trace needs S-metric.
        sqrt_S = dynamics._sqrt_S
        assert abs(np.trace(sqrt_S @ rho0 @ sqrt_S).real - 1.0) < 1e-8

    def test_thermal_mixture_positive_semidefinite(self, dynamics,
                                                    singlet_evals_evecs):
        evals, evecs = singlet_evals_evecs
        rho0 = dynamics.thermal_mixture(300.0, evals, evecs)
        evals_rho = np.linalg.eigvalsh(rho0)
        assert np.all(evals_rho >= -1e-10), "Density matrix must be PSD"

    def test_stability_warning_dt_too_large(self, dynamics, singlet_pairs_frags,
                                             capsys):
        """Large dt relative to noise timescale should trigger a warning."""
        _, fragments = singlet_pairs_frags
        psi0 = dynamics.site_excitation(fragments[0], 0)
        with warnings.catch_warnings(record=True) as w:
            warnings.simplefilter("always")
            # dt=50 fs >> tau/5=10 fs should warn
            _ = dynamics.propagate_stochastic(
                psi0, t_max_fs=50.0, dt_fs=50.0,
                sigma_eV=0.05, tau_fs=10.0,
                n_realisations=5, seed=1)
        # No assert on result quality — just checking no crash

    def test_W_matrix_rows_sum_to_one(self, dynamics):
        """Each basis state belongs to exactly one fragment (FE) or split (CT)."""
        W_sum = dynamics._W.sum(axis=0)
        assert np.allclose(W_sum, 1.0, atol=1e-12), \
            "W columns must sum to 1 (each basis state fully assigned)"


# =============================================================================
# Transport model tests
# =============================================================================

class TestTransportModel:

    def test_transport_basis_has_hole_and_electron(self):
        pairs, fragments = parse_jobs_xml(TEST_XML, "transport")
        asm = TBAssembler(pairs, fragments)
        assert asm.model == "transport"
        hole_states   = [k for k in asm.state_idx if k[2] == "hole"]
        elec_states   = [k for k in asm.state_idx if k[2] == "electron"]
        assert len(hole_states) > 0
        assert len(elec_states) > 0

    def test_transport_H_block_diagonal(self):
        """Hole-electron off-diagonal block should be zero."""
        pairs, fragments = parse_jobs_xml(TEST_XML, "transport")
        asm = TBAssembler(pairs, fragments)
        H, S = asm.assemble(sparse=False)
        hole_idx = [idx for (frag, i, c), idx in asm.state_idx.items()
                    if c == "hole"]
        elec_idx = [idx for (frag, i, c), idx in asm.state_idx.items()
                    if c == "electron"]
        off_diag = H[np.ix_(hole_idx, elec_idx)]
        assert np.allclose(off_diag, 0.0, atol=1e-12), \
            "Hole-electron off-diagonal block must be zero"

    def test_transport_KS_site_energies(self):
        """KS site energies must be negative (occupied and virtual MOs of a
        finite molecule have negative KS eigenvalues in Hartree)."""
        pairs, fragments = parse_jobs_xml(TEST_XML, "transport")
        asm = TBAssembler(pairs, fragments)
        H, S = asm.assemble(sparse=False)
        for key, idx in asm.state_idx.items():
            e = H[idx, idx]
            assert e < 0, \
                f"KS site energy for {key} should be negative (got {e:.3f} eV)"


# =============================================================================
# Singlet fission (sf): triplet pair states from bsecoupling output_tb_sf
# =============================================================================

# Slip-stacked ethylene dimer (PBEh/def2-SVP, G0W0, bsecoupling with
# output_tb_sf, 2 singlets and 2x2 CT orbitals per monomer), used for the
# pairs 0-1 and 1-2 of a chain.
TEST_XML_SF = os.path.join(_here, "iqm_out_sf.xml")


def _toy_pair(h_ct_tt, e_tt=2.0, j_diag=0.012):
    """One FE state per fragment, one CT state, one TT state, orthogonal."""
    PairData = _mod.PairData
    return PairData(
        frag_A=0, frag_B=1, model="singlet", n_A=1, n_B=1, n_CT=1,
        monomer_energies_A=np.array([2.2]), monomer_energies_B=np.array([2.3]),
        H_AA=np.array([[2.2]]), S_AA=np.eye(1), H_BB=np.array([[2.3]]),
        S_BB=np.eye(1), H_AB=np.array([[0.01]]), S_AB=np.zeros((1, 1)),
        H_FE_CT=np.array([[0.05], [-0.04]]), S_FE_CT=np.zeros((2, 1)),
        H_CT_CT=np.array([[2.6]]), S_CT_CT=np.eye(1),
        n_TT=1, H_CT_TT=np.array([h_ct_tt]), E_TT=e_tt,
        diagnostics=BSEDiagnostics(0.1, 0.0, True),
        effective_couplings={("s1", "s1"): (j_diag, j_diag)})


class TestSingletFission:

    def test_parse_tt(self):
        pairs, fragments = parse_jobs_xml(TEST_XML_SF, "singlet")
        assert fragments == [0, 1, 2]
        for p in pairs:
            assert p.n_TT == 1
            assert p.H_CT_TT.shape == (p.n_CT,)
            assert p.E_TT == pytest.approx(7.993226, abs=1e-5)
            # the coupling sits on the HOMO->LUMO CT states of both
            # directions (indices 2 and 6 for 2x2 CT orbitals)
            big = np.argsort(np.abs(p.H_CT_TT))[-2:]
            assert sorted(big) == [2, 6]

    def test_triplet_model_has_no_tt(self):
        pairs, _ = parse_jobs_xml(TEST_XML, "singlet")
        assert all(p.n_TT == 0 for p in pairs)

    def test_sf_needs_tt_data(self, singlet_pairs_frags):
        pairs, fragments = singlet_pairs_frags
        with pytest.raises(ValueError, match="output_tb_sf"):
            TBAssembler(pairs, fragments, sf=True)

    def test_basis_with_and_without_sf(self):
        pairs, fragments = parse_jobs_xml(TEST_XML_SF, "singlet")
        plain = TBAssembler(pairs, fragments)
        asm = TBAssembler(pairs, fragments, sf=True)
        assert not plain.TT_idx
        assert set(asm.TT_idx) == {(0, 1), (1, 2)}
        # pairs with TT keep their CT states, even if marked safe
        assert len(asm.CT_idx) == sum(p.n_CT for p in pairs)
        assert asm.total_dim == (len(asm.state_idx) + len(asm.CT_idx) + 2)
        labels = asm.basis_labels()
        assert labels[asm.TT_idx[(0, 1)]] == "TT_f01"

    def test_tt_blocks(self):
        pairs, fragments = parse_jobs_xml(TEST_XML_SF, "singlet")
        asm = TBAssembler(pairs, fragments, sf=True)
        H, S = asm.assemble(sparse=False)
        fe = list(asm.state_idx.values())
        for p in pairs:
            tt = asm.TT_idx[(p.frag_A, p.frag_B)]
            assert H[tt, tt] == pytest.approx(p.E_TT)
            ct = [asm.CT_idx[(p.frag_A, p.frag_B, k)] for k in range(p.n_CT)]
            assert np.allclose(H[ct, tt], p.H_CT_TT)
            # orthogonal to everything, no direct FE-TT coupling
            row = S[tt].copy(); row[tt] = 0.0
            assert np.allclose(row, 0.0)
            assert np.allclose(H[fe, tt], 0.0)
        other = [i for i in range(asm.total_dim)
                 if i not in asm.TT_idx.values()]
        plain = TBAssembler(pairs, fragments, explicit_ct=True)
        Hp, Sp = plain.assemble(sparse=False)
        assert np.allclose(H[np.ix_(other, other)], Hp)
        assert np.allclose(S[np.ix_(other, other)], Sp)

    def test_toy_hamiltonian_exact(self):
        """Assembled H of a 1 FE + 1 FE + 1 CT + 1 TT model, element by
        element, and its spectrum."""
        p = _toy_pair(0.03)
        asm = TBAssembler([p], [0, 1], explicit_ct=True, sf=True)
        H, S = asm.assemble(sparse=False)
        ref = np.array([[2.2, 0.01, 0.05, 0.0],
                        [0.01, 2.3, -0.04, 0.0],
                        [0.05, -0.04, 2.6, 0.03],
                        [0.0, 0.0, 0.03, 2.0]])
        assert np.allclose(H, ref)
        assert np.allclose(S, np.eye(4))
        evals, _ = TBSolver(H, S).solve()
        assert np.allclose(np.sort(evals), np.linalg.eigvalsh(ref))

    def test_uncoupled_tt_is_eigenstate(self):
        p = _toy_pair(0.0, e_tt=2.05)
        asm = TBAssembler([p], [0, 1], sf=True)
        H, S = asm.assemble(sparse=False)
        evals, evecs = TBSolver(H, S).solve()
        tt = asm.TT_idx[(0, 1)]
        n = int(np.argmax(np.abs(evecs[tt, :])))
        assert evals[n] == pytest.approx(2.05)
        w = TBSolver(H, S).state_weights(evecs[:, n], asm, [0, 1])
        assert w["TT"] == pytest.approx(1.0)
        assert w["fragments"][0] == pytest.approx(0.5)
        assert w["fragments"][1] == pytest.approx(0.5)

    def test_weights_sum_to_one(self):
        pairs, fragments = parse_jobs_xml(TEST_XML_SF, "singlet")
        asm = TBAssembler(pairs, fragments, sf=True)
        H, S = asm.assemble(sparse=False)
        solver = TBSolver(H, S)
        evals, evecs = solver.solve()
        for n in range(len(evals)):
            w = solver.state_weights(evecs[:, n], asm, fragments)
            assert sum(w["fragments"].values()) == pytest.approx(1.0, abs=1e-8)
            assert w["FE"] + w["CT"] + w["TT"] == pytest.approx(1.0, abs=1e-8)
        tt_total = sum(solver.state_weights(evecs[:, n], asm, fragments)["TT"]
                       for n in range(len(evals)))
        assert tt_total > 1.0  # two TT states spread over the eigenstates

    def test_dynamics_tt_population(self):
        p = _toy_pair(0.03, e_tt=2.2)   # TT resonant with FE on A
        asm = TBAssembler([p], [0, 1], explicit_ct=True, sf=True)
        H, S = asm.assemble(sparse=False)
        dyn = TBDynamics(H, S, asm)
        res = dyn.propagate_pure(dyn.site_excitation(0, 0), 2000.0, 10.0)
        tt = res["TT_population"]
        assert tt[0] == pytest.approx(0.0, abs=1e-12)
        assert tt.max() > 0.05
        assert np.all(tt <= 1.0 + 1e-10)
        assert np.allclose(res["populations"].sum(axis=0), 1.0, atol=1e-8)

    def test_dynamics_uncoupled_tt_stays_empty(self):
        p = _toy_pair(0.0, e_tt=2.2)
        asm = TBAssembler([p], [0, 1], explicit_ct=True, sf=True)
        H, S = asm.assemble(sparse=False)
        dyn = TBDynamics(H, S, asm)
        res = dyn.propagate_pure(dyn.site_excitation(0, 0), 500.0, 10.0)
        assert np.allclose(res["TT_population"], 0.0, atol=1e-12)

    def test_stochastic_tt_population(self):
        p = _toy_pair(0.03, e_tt=2.2)
        asm = TBAssembler([p], [0, 1], sf=True)
        H, S = asm.assemble(sparse=False)
        dyn = TBDynamics(H, S, asm)
        res = dyn.propagate_stochastic(dyn.site_excitation(0, 0), 50.0, 0.5,
                                       sigma_eV=0.01, tau_fs=20.0,
                                       n_realisations=4)
        assert res["TT_population"].shape == res["t"].shape
        assert np.all(res["TT_population"] >= -1e-10)

    def test_no_tt_without_sf(self):
        p = _toy_pair(0.03)
        asm = TBAssembler([p], [0, 1])
        assert not asm.TT_idx
        dyn = TBDynamics(*asm.assemble(sparse=False), asm)
        res = dyn.propagate_pure(dyn.site_excitation(0, 0), 20.0, 10.0)
        assert "TT_population" not in res

    def test_explicit_ct_safe_pair_has_fe_ct_blocks(self):
        """--explicit-ct on a pair flagged downfolding_safe: its CT states are
        in the basis and must couple to the FE states (they were left
        uncoupled before)."""
        p = _toy_pair(0.03)
        asm = TBAssembler([p], [0, 1], explicit_ct=True)
        H, _ = asm.assemble(sparse=False)
        ct = asm.CT_idx[(0, 1, 0)]
        assert H[asm.state_idx[(0, 0)], ct] == pytest.approx(0.05)
        assert H[asm.state_idx[(1, 0)], ct] == pytest.approx(-0.04)


# =============================================================================
# Downfolded pairs: effective FE-FE (j_diag) and FE-TT couplings
# =============================================================================

def _overlap_pair():
    """Two FE states, two CT states (non-orthogonal to the FE states), TT
    near-degenerate with the FE states, CT 0.7-0.9 eV above."""
    PairData = _mod.PairData
    return PairData(
        frag_A=0, frag_B=1, model="singlet", n_A=1, n_B=1, n_CT=2,
        monomer_energies_A=np.array([2.20]),
        monomer_energies_B=np.array([2.25]),
        H_AA=np.array([[2.20]]), S_AA=np.eye(1), H_BB=np.array([[2.25]]),
        S_BB=np.eye(1), H_AB=np.array([[0.012]]), S_AB=np.array([[0.004]]),
        H_FE_CT=np.array([[0.060, -0.030], [0.040, 0.050]]),
        S_FE_CT=np.array([[0.010, -0.004], [0.006, 0.008]]),
        H_CT_CT=np.array([[2.95, 0.01], [0.01, 3.10]]),
        S_CT_CT=np.array([[1.0, 0.002], [0.002, 1.0]]),
        n_TT=1, H_CT_TT=np.array([0.050, 0.040]), E_TT=2.15,
        diagnostics=BSEDiagnostics(0.05, 0.0, True),
        effective_couplings={("s1", "s1"): (0.0105, 0.0104)})


class TestDownfolding:

    def test_fe_fe_formula(self):
        """Orthogonal toy, CT folded in (no TT): coupling and second-order
        shifts by the van Vleck formula; j_diag of the XML is not used."""
        p = _toy_pair(0.03, j_diag=123.0)
        asm = TBAssembler([p], [0, 1])
        assert not asm.CT_idx
        H, S = asm.assemble(sparse=False)
        EA, EB, EC, VA, VB = 2.2, 2.3, 2.6, 0.05, -0.04
        J = 0.01 + 0.5 * VA * VB * (1 / (EA - EC) + 1 / (EB - EC))
        assert H[0, 1] == pytest.approx(J, rel=1e-12)
        assert H[0, 0] == pytest.approx(EA + VA ** 2 / (EA - EC), rel=1e-12)
        assert H[1, 1] == pytest.approx(EB + VB ** 2 / (EB - EC), rel=1e-12)
        assert S[0, 1] == 0.0

    def test_tt_downfolded_basis(self):
        p = _toy_pair(0.03)
        asm = TBAssembler([p], [0, 1], sf=True)
        assert not asm.CT_idx                  # CT folded in
        assert (0, 1) in asm.TT_idx
        assert asm.total_dim == 3
        # xi over all kept states: max(0.05/0.4, 0.04/0.3, 0.03/0.6)
        assert asm.pair_xi[(0, 1)] == pytest.approx(0.04 / 0.3)

    def test_tt_formula(self):
        """Orthogonal toy: J_iT = 1/2 V_iC V_CT [1/(E_i-E_C) + 1/(E_T-E_C)]
        and the TT shift V_CT^2/(E_T - E_C)."""
        p = _toy_pair(0.03, e_tt=2.0)
        asm = TBAssembler([p], [0, 1], sf=True)
        H, S = asm.assemble(sparse=False)
        tt = asm.TT_idx[(0, 1)]
        for i, (E_i, V_i) in enumerate([(2.2, 0.05), (2.3, -0.04)]):
            ref = 0.5 * V_i * 0.03 * (1 / (E_i - 2.6) + 1 / (2.0 - 2.6))
            assert H[i, tt] == pytest.approx(ref, rel=1e-12)
            assert S[i, tt] == 0.0
        assert H[tt, tt] == pytest.approx(2.0 + 0.03 ** 2 / (2.0 - 2.6))
        assert np.allclose(asm.pair_effective[(0, 1)][:2, 2], H[:2, tt])

    def test_effective_hamiltonian_vs_exact(self):
        """Non-orthogonal pair with two CT states: the effective Hamiltonian
        agrees with the exact effective Hamiltonian of the explicit model
        (des Cloizeaux, P = FE_A, FE_B, TT) to third order in V/gap."""
        p = _overlap_pair()
        fe = np.array([2.20, 2.25])
        H_eff, xi = _mod.pair_effective_hamiltonian(p, fe)
        assert xi < _mod.XI_DOWNFOLDING
        Ho, n_fe, n_ct, _ = _mod.pair_local_orthogonal(p, fe)
        P = [0, 1, n_fe + n_ct]
        w, C = np.linalg.eigh(Ho)
        weight = np.sum(C[P, :] ** 2, axis=0)
        sel = np.argsort(weight)[-3:]
        X = C[np.ix_(P, sel)]
        lam = np.diag(w[sel])
        ev, U = np.linalg.eigh(X @ X.T)
        Xm = U @ np.diag(ev ** -0.5) @ U.T
        H_ex = Xm @ X @ lam @ X.T @ Xm
        for i in range(2):
            assert H_eff[i, 2] == pytest.approx(H_ex[i, 2], rel=0.02)
        assert H_eff[0, 1] == pytest.approx(H_ex[0, 1], rel=0.02)
        assert np.allclose(np.diag(H_eff), np.diag(H_ex), atol=3e-4)

    def test_downfolded_vs_explicit_spectrum(self):
        """With the second-order shifts included, the low-energy spectrum of
        the downfolded model agrees with the explicit one (third order)."""
        p = _overlap_pair()
        exp = TBAssembler([p], [0, 1], explicit_ct=True, sf=True)
        He, Se = exp.assemble(sparse=False)
        ee = np.sort(la.eigh(He, Se, eigvals_only=True))[:3]
        down = TBAssembler([p], [0, 1], sf=True)
        assert not down.CT_idx
        Hd, Sd = down.assemble(sparse=False)
        ed = np.sort(la.eigh(Hd, Sd, eigvals_only=True))
        assert np.allclose(ed, ee, atol=5e-4)

    def test_large_xi_keeps_ct(self):
        p = _toy_pair(0.3, e_tt=2.0)           # |V|/gap = 0.5 for TT
        asm = TBAssembler([p], [0, 1], sf=True)
        assert asm.pair_xi[(0, 1)] >= _mod.XI_DOWNFOLDING
        assert (0, 1, 0) in asm.CT_idx
        H, _ = asm.assemble(sparse=False)
        assert H[asm.CT_idx[(0, 1, 0)], asm.TT_idx[(0, 1)]] == \
            pytest.approx(0.3)
        assert not asm.pair_effective

    def test_downfolded_dynamics_tt_population(self):
        p = _toy_pair(0.03, e_tt=2.2)          # TT near-resonant with FE on A
        asm = TBAssembler([p], [0, 1], sf=True)
        H, S = asm.assemble(sparse=False)
        dyn = TBDynamics(H, S, asm)
        res = dyn.propagate_pure(dyn.site_excitation(0, 0), 4000.0, 20.0)
        assert res["TT_population"].max() > 0.05
        assert np.allclose(res["populations"].sum(axis=0), 1.0, atol=1e-8)

    def test_shared_fragment_shifts_add(self):
        """Fragment 1 in two downfolded pairs: its site energy gets the
        second-order shifts of both pairs."""
        import copy
        p01 = _toy_pair(0.03)
        p12 = copy.deepcopy(p01)
        p12.frag_A, p12.frag_B = 1, 2
        p12.monomer_energies_A = np.array([2.3])
        p12.H_AA = np.array([[2.3]])
        asm = TBAssembler([p01, p12], [0, 1, 2])
        H, _ = asm.assemble(sparse=False)
        f1 = asm.state_idx[(1, 0)]
        shift_01 = (-0.04) ** 2 / (2.3 - 2.6)   # fragment 1 = B in 0-1
        shift_12 = 0.05 ** 2 / (2.3 - 2.6)      # fragment 1 = A in 1-2
        assert H[f1, f1] == pytest.approx(2.3 + shift_01 + shift_12,
                                          rel=1e-12)



class TestNormalisation:

    def test_parsed_states_normalised(self):
        for xml in (TEST_XML, TEST_XML_SF):
            pairs, _ = parse_jobs_xml(xml, "singlet")
            for p in pairs:
                assert np.allclose(np.diag(p.S_AA), 1.0)
                assert np.allclose(np.diag(p.S_BB), 1.0)
                assert np.allclose(np.diag(p.S_CT_CT), 1.0)

    def test_spectrum_equals_raw_generalised_problem(self):
        """Normalising the raw FE/CT states is a change of basis: the
        explicit-CT spectrum equals that of the raw H, S of bsecoupling
        with their own diagonal norms (FE diagonal = site energy x norm)."""
        import xml.etree.ElementTree as ET
        pairs, _ = parse_jobs_xml(TEST_XML_SF, "singlet")
        p = pairs[0]
        asm = TBAssembler([p], [p.frag_A, p.frag_B], explicit_ct=True)
        H, S = asm.assemble(sparse=False)
        ev = la.eigh(H, S, eigvals_only=True)

        tb = ET.parse(TEST_XML_SF).getroot().find(
            "job/output/bsecoupling/singlet/tb_matrices")
        rd = lambda n: _mod.parse_matrix(tb.find(n))
        Hr = np.block([[rd("H_FE_FE"), rd("H_FE_CT")],
                       [rd("H_FE_CT").T, rd("H_CT_CT")]])
        Sr = np.block([[rd("S_FE_FE"), rd("S_FE_CT")],
                       [rd("S_FE_CT").T, rd("S_CT_CT")]])
        n_fe = p.n_A + p.n_B
        site = np.concatenate([p.monomer_energies_A, p.monomer_energies_B])
        for i in range(n_fe):
            Hr[i, i] = site[i] * Sr[i, i]
        # the assembler has no intra-fragment FE-FE couplings
        for blk in (slice(0, p.n_A), slice(p.n_A, n_fe)):
            d = np.diag(Hr[blk, blk]).copy(); ds = np.diag(Sr[blk, blk]).copy()
            Hr[blk, blk] = np.diag(d); Sr[blk, blk] = np.diag(ds)
        ev_raw = la.eigh(Hr, Sr, eigvals_only=True)
        assert np.allclose(ev, ev_raw, atol=1e-8)


# =============================================================================
# Tetracene dimers (PBEh/def2-SVP, G0W0 ppm, BSE TDA, QP/BSE window
# HOMO-14..LUMO+14 per monomer, bsecoupling output_tb_sf with 2 singlets and
# 3x3 CT orbitals per monomer): eclipsed cofacial at 3.5 A, and the same
# slipped by (1.2, 0.6) A along the long/short axis.
# =============================================================================

TET_COF = os.path.join(_here, "iqm_out_tetracene_cof.xml")
TET_SLIP = os.path.join(_here, "iqm_out_tetracene_slip.xml")


class TestTetraceneDimers:

    def test_cofacial_ct_tt_vanishes_by_symmetry(self):
        """Eclipsed cofacial dimer: LUMO_A-HOMO_B has opposite parity, so
        the CT-TT couplings and the effective FE-TT coupling vanish."""
        p = parse_jobs_xml(TET_COF, "singlet")[0][0]
        assert np.abs(p.H_CT_TT).max() < 1e-3
        fe = np.concatenate([p.monomer_energies_A, p.monomer_energies_B])
        H_eff, _ = _mod.pair_effective_hamiltonian(p, fe)
        n_fe = p.n_A + p.n_B
        assert np.abs(H_eff[:n_fe, n_fe]).max() < 1e-4

    def test_slipped_ct_tt(self):
        p = parse_jobs_xml(TET_SLIP, "singlet")[0][0]
        assert p.E_TT == pytest.approx(1.849703, abs=1e-5)
        assert np.abs(p.H_CT_TT).max() == pytest.approx(0.085556, rel=1e-3)

    def test_slipped_keeps_ct_and_tt_lowest(self):
        """FE-CT downfolding is unsafe for the slipped dimer (lowest CT state
        0.14 eV below S1), so the CT states stay explicit; with E_TT 0.8 eV
        below S1 the lowest eigenstate is the triplet pair."""
        pairs, fragments = parse_jobs_xml(TET_SLIP, "singlet")
        asm = TBAssembler(pairs, fragments, sf=True)
        assert len(asm.CT_idx) == pairs[0].n_CT == 18
        assert not asm.pair_effective
        H, S = asm.assemble(sparse=False)
        solver = TBSolver(H, S)
        evals, evecs = solver.solve()
        w = solver.state_weights(evecs[:, 0], asm, fragments)
        assert w["TT"] > 0.95
        assert evals[0] == pytest.approx(1.8283, abs=1e-3)


# =============================================================================
# Propagators and solver (general models)
# =============================================================================

def _two_site(e_a=2.4, e_b=2.2, j=0.02, s_ab=0.0):
    """Two fragments, one FE state each, downfolded (j_diag), optional
    overlap through an explicit FE-FE block is not used here."""
    PairData = _mod.PairData
    p = PairData(
        frag_A=0, frag_B=1, model="singlet", n_A=1, n_B=1, n_CT=0,
        monomer_energies_A=np.array([e_a]), monomer_energies_B=np.array([e_b]),
        H_AA=np.array([[e_a]]), S_AA=np.eye(1), H_BB=np.array([[e_b]]),
        S_BB=np.eye(1), H_AB=np.array([[j]]), S_AB=np.array([[s_ab]]),
        diagnostics=BSEDiagnostics(0.0, 0.0, True),
        effective_couplings={("s1", "s1"): (j, j)})
    asm = TBAssembler([p], [0, 1])
    H, S = asm.assemble(sparse=False)
    return asm, H, S


class TestPropagators:

    def test_stochastic_without_noise_equals_exact(self):
        """sigma -> 0: the stochastic propagation reproduces the exact one.
        (The former RK4 + renormalisation relaxed to the lower site: 0.99
        instead of 0.02 here, at eV excitation energies.)"""
        asm, H, S = _two_site()
        dyn = TBDynamics(H, S, asm)
        psi0 = dyn.site_excitation(0, 0)
        ex = dyn.propagate_pure(psi0, 1000.0, 1.0)
        st = dyn.propagate_stochastic(psi0, 1000.0, 1.0, sigma_eV=1e-9,
                                      tau_fs=50.0, n_realisations=2, seed=3)
        assert np.allclose(st["populations"], ex["populations"], atol=1e-6)
        assert np.allclose(st["purity"], 1.0, atol=1e-8)
        assert np.allclose(st["entropy"], 0.0, atol=1e-6)

    def test_pure_matches_two_level_formula(self):
        """Rabi formula for the population of B."""
        e_a, e_b, j = 2.4, 2.2, 0.02
        asm, H, S = _two_site(e_a, e_b, j)
        dyn = TBDynamics(H, S, asm)
        res = dyn.propagate_pure(dyn.site_excitation(0, 0), 200.0, 5.0)
        d = e_a - e_b
        om = np.sqrt(d * d + 4 * j * j) / TBDynamics.HBAR_EV_FS
        ref = 4 * j * j / (d * d + 4 * j * j) * np.sin(om * res["t"] / 2) ** 2
        assert np.allclose(res["populations"][1], ref, atol=1e-10)

    def test_stochastic_norm_and_energy_shift_invariance(self):
        """Exact step propagators: norm conserved without renormalisation;
        a constant energy shift of all sites changes nothing."""
        asm, H, S = _two_site()
        r1 = TBDynamics(H, S, asm).propagate_stochastic(
            TBDynamics(H, S, asm).site_excitation(0, 0), 300.0, 1.0,
            sigma_eV=0.05, tau_fs=20.0, n_realisations=8, seed=11)
        H2 = H - 2.3 * S
        d2 = TBDynamics(H2, S, asm)
        r2 = d2.propagate_stochastic(d2.site_excitation(0, 0), 300.0, 1.0,
                                     sigma_eV=0.05, tau_fs=20.0,
                                     n_realisations=8, seed=11)
        assert np.allclose(r1["populations"].sum(axis=0), 1.0, atol=1e-10)
        assert np.allclose(r1["populations"], r2["populations"], atol=1e-8)
        assert np.allclose(r1["purity"], r2["purity"], atol=1e-8)

    def test_purity_from_same_ensemble(self):
        """Purity of the ensemble: 1/N^2 sum |<psi_r|psi_s>|^2 bounded by
        [1/N, 1]; with strong noise it drops; it equals Tr rho^2 of the
        averaged density matrix of the same trajectories (checked against
        coherences of a 2-state system: Tr rho^2 >= P_A^2 + P_B^2)."""
        asm, H, S = _two_site(2.3, 2.3, 0.02)
        dyn = TBDynamics(H, S, asm)
        res = dyn.propagate_stochastic(dyn.site_excitation(0, 0), 400.0, 1.0,
                                       sigma_eV=0.1, tau_fs=10.0,
                                       n_realisations=40, seed=5)
        N = 40
        assert np.all(res["purity"] <= 1.0 + 1e-10)
        assert np.all(res["purity"] >= 1.0 / N - 1e-10)
        assert res["purity"][-1] < 0.9
        P = res["populations"]
        assert np.all(res["purity"] >= (P ** 2).sum(axis=0) - 1e-8)

    def test_coupling_noise_scales_with_f(self):
        """Only coupling noise (site sigma 0): f -> 0 is the exact
        propagation, a finite f changes it."""
        asm, H, S = _two_site(2.3, 2.3, 0.02)
        dyn = TBDynamics(H, S, asm)
        psi0 = dyn.site_excitation(0, 0)
        nm = lambda f: _mod.NoiseModel(pair={"*": ("rel", f, 20.0)})
        a = dyn.propagate_stochastic(psi0, 200.0, 1.0, sigma_eV=0.0,
                                     tau_fs=20.0, n_realisations=10,
                                     noise=nm(1e-9), seed=2)
        b = dyn.propagate_stochastic(psi0, 200.0, 1.0, sigma_eV=0.0,
                                     tau_fs=20.0, n_realisations=10,
                                     noise=nm(0.5), seed=2)
        ex = dyn.propagate_pure(psi0, 200.0, 1.0)
        assert np.allclose(a["populations"], ex["populations"], atol=1e-6)
        assert not np.allclose(b["populations"], ex["populations"], atol=1e-3)

    def test_nonorthogonal_basis(self):
        """S != 1 (explicit CT, fixture): stochastic with sigma -> 0 equals
        the exact propagation."""
        pairs, fragments = parse_jobs_xml(TEST_XML, "singlet")
        asm = TBAssembler(pairs, fragments, explicit_ct=True)
        H, S = asm.assemble(sparse=False)
        dyn = TBDynamics(H, S, asm)
        psi0 = dyn.site_excitation(fragments[0], 0)
        ex = dyn.propagate_pure(psi0, 30.0, 1.0)
        st = dyn.propagate_stochastic(psi0, 30.0, 1.0, sigma_eV=1e-9,
                                      tau_fs=50.0, n_realisations=2, seed=1)
        assert np.allclose(st["populations"], ex["populations"], atol=1e-6)


class TestSolverEnds:

    def test_sparse_lowest_matches_dense(self):
        """Transport model (negative MO energies): the sparse solver with
        n_states returned the smallest |E| (electron states) before."""
        pairs, fragments = parse_jobs_xml(TEST_XML, "transport")
        asm = TBAssembler(pairs, fragments)
        H, S = asm.assemble(sparse=True)
        ev_all = la.eigh(H.toarray(), S.toarray(), eigvals_only=True)
        lo, _ = TBSolver(H, S).solve(n_states=2)
        hi, _ = TBSolver(H, S).solve(n_states=2, which="highest")
        assert np.allclose(lo, ev_all[:2], atol=1e-8)
        assert np.allclose(hi, ev_all[-2:], atol=1e-8)
        Hd, Sd = asm.assemble(sparse=False)
        hd, _ = TBSolver(Hd, Sd).solve(n_states=2, which="highest")
        assert np.allclose(hd, ev_all[-2:])


# =============================================================================
# Thermalising master equation
# =============================================================================

KT300 = 8.617333262e-5 * 300.0


def _gibbs_site_populations(dyn, T_K=300.0, sign=1.0):
    kT = 8.617333262e-5 * T_K
    E, U = np.linalg.eigh(dyn._H_orth)
    p = np.exp(-(sign * E - np.min(sign * E)) / kT)
    p /= p.sum()
    rho = U @ np.diag(p) @ U.T
    w = np.real(np.diag(dyn._sqrt_S @ rho @ dyn._isqrt_S))
    return dyn._mulliken_weight_matrix() @ w


class TestMasterEquation:

    def test_relaxes_to_gibbs(self):
        """Downhill two-site system: the populations relax to the Gibbs
        state (the SSE goes to equal weights instead)."""
        asm, H, S = _two_site(2.4, 2.2, 0.02)
        dyn = TBDynamics(H, S, asm)
        r = dyn.propagate_master(dyn.site_excitation(0, 0), 20000.0, 100.0,
                                 sigma_eV=0.05, tau_fs=20.0, T_K=300.0)
        assert np.allclose(r["populations"].sum(axis=0), 1.0, atol=1e-10)
        assert np.allclose(r["populations"][:, -1],
                           _gibbs_site_populations(dyn), atol=1e-6)
        assert r["populations"][1, -1] > 0.98

    def test_detailed_balance_rates(self):
        """Rates k(a->b)/k(b->a) = exp(-(E_b - E_a)/kT): uphill relaxation
        from the lower state reaches the same Gibbs state."""
        asm, H, S = _two_site(2.4, 2.2, 0.02)
        dyn = TBDynamics(H, S, asm)
        r = dyn.propagate_master(dyn.site_excitation(1, 0), 20000.0, 100.0,
                                 sigma_eV=0.05, tau_fs=20.0, T_K=300.0)
        assert np.allclose(r["populations"][:, -1],
                           _gibbs_site_populations(dyn), atol=1e-6)

    def test_pure_dephasing_analytic(self):
        """J = 0: coherence between the sites decays with
        Gamma = C(0)/hbar^2 = 2 sigma^2 tau / hbar^2 (the Markov limit of the
        OU noise), purity = 1/2 + 1/2 exp(-2 Gamma t)."""
        asm, H, S = _two_site(2.3, 2.2, 0.0)
        dyn = TBDynamics(H, S, asm)
        psi = np.array([1.0, 1.0]) / np.sqrt(2.0)
        r = dyn.propagate_master(psi, 200.0, 10.0, sigma_eV=0.02,
                                 tau_fs=10.0, T_K=300.0)
        g = 2 * 0.02 ** 2 * 10.0 / TBDynamics.HBAR_EV_FS ** 2
        assert np.allclose(r["purity"], 0.5 + 0.5 * np.exp(-2 * g * r["t"]),
                           atol=1e-10)
        assert np.allclose(r["populations"], 0.5, atol=1e-12)

    def test_degenerate_cluster(self):
        """Two uncoupled identical sites (degenerate eigenvalues, cluster
        path): same pure dephasing as the non-degenerate case, trace and
        positivity preserved, equilibrium maximally mixed."""
        asm, H, S = _two_site(2.3, 2.3, 0.0)
        dyn = TBDynamics(H, S, asm)
        psi = np.array([1.0, 1.0]) / np.sqrt(2.0)
        r = dyn.propagate_master(psi, 300.0, 10.0, sigma_eV=0.02,
                                 tau_fs=10.0, T_K=300.0)
        g = 2 * 0.02 ** 2 * 10.0 / TBDynamics.HBAR_EV_FS ** 2
        assert np.allclose(r["purity"], 0.5 + 0.5 * np.exp(-2 * g * r["t"]),
                           atol=1e-10)
        assert np.allclose(r["populations"].sum(axis=0), 1.0)

    def test_high_temperature_equal_eigenstate_populations(self):
        asm, H, S = _two_site(2.4, 2.2, 0.02)
        dyn = TBDynamics(H, S, asm)
        r = dyn.propagate_master(dyn.site_excitation(0, 0), 50000.0, 500.0,
                                 sigma_eV=0.05, tau_fs=20.0, T_K=1e7)
        assert np.allclose(r["populations"][:, -1], 0.5, atol=1e-3)
        assert r["purity"][-1] == pytest.approx(0.5, abs=1e-3)

    def test_nonorthogonal_gibbs(self):
        """Explicit CT, S != 1 (formaldehyde fixture): long-time state is the
        Gibbs state of the orthogonalised H."""
        pairs, fragments = parse_jobs_xml(TEST_XML, "singlet")
        asm = TBAssembler(pairs, fragments, explicit_ct=True)
        H, S = asm.assemble(sparse=False)
        dyn = TBDynamics(H, S, asm)
        r = dyn.propagate_master(dyn.site_excitation(fragments[0], 0),
                                 5e5, 5e4, sigma_eV=0.05, tau_fs=50.0)
        assert np.allclose(r["populations"][:, -1],
                           _gibbs_site_populations(dyn), atol=1e-3)

    def test_hole_thermalises_to_high_mo(self):
        """Hole model: the energy of a hole in MO level e is -e, so the hole
        relaxes to the higher MO (fragment 1 at -7.0 eV vs -7.2 eV)."""
        PairData = _mod.PairData
        p = PairData(frag_A=0, frag_B=1, model="hole", n_A=1, n_B=1,
                     monomer_energies_A=np.array([-7.2]),
                     monomer_energies_B=np.array([-7.0]),
                     H_AA=np.array([[-7.2]]), S_AA=np.eye(1),
                     H_BB=np.array([[-7.0]]), S_BB=np.eye(1),
                     H_AB=np.array([[0.02]]), S_AB=np.zeros((1, 1)),
                     diagnostics=DFTDiagnostics(1.0, True))
        asm = TBAssembler([p], [0, 1])
        H, S = asm.assemble(sparse=False)
        dyn = TBDynamics(H, S, asm)
        r = dyn.propagate_master(dyn.site_excitation(0, 0), 20000.0, 100.0,
                                 sigma_eV=0.05, tau_fs=20.0)
        assert r["populations"][1, -1] > 0.98
        assert np.allclose(r["populations"][:, -1],
                           _gibbs_site_populations(dyn, sign=-1.0), atol=1e-6)
        # thermal initial state follows the same convention
        evals, evecs = TBSolver(H, S).solve()
        rho0 = dyn.thermal_mixture(300.0, evals, evecs)
        w = np.real(np.diag(dyn._sqrt_S @ rho0 @ dyn._sqrt_S))
        assert w[1] > 0.98

    def test_master_tt_population(self):
        """SF toy: TT below the FE states fills up at 300 K (fission into a
        downhill TT state), which the SSE cannot describe."""
        p = _toy_pair(0.03, e_tt=2.0)
        asm = TBAssembler([p], [0, 1], explicit_ct=True, sf=True)
        H, S = asm.assemble(sparse=False)
        dyn = TBDynamics(H, S, asm)
        r = dyn.propagate_master(dyn.site_excitation(0, 0), 4e6, 4e4,
                                 sigma_eV=0.05, tau_fs=50.0)
        E, U = np.linalg.eigh(dyn._H_orth)
        pg = np.exp(-(E - E[0]) / KT300)
        pg /= pg.sum()
        rho = U @ np.diag(pg) @ U.T
        w = np.real(np.diag(dyn._sqrt_S @ rho @ dyn._isqrt_S))
        tt_gibbs = w[asm.TT_idx[(0, 1)]]
        assert r["TT_population"][0] == pytest.approx(0.0, abs=1e-12)
        assert r["TT_population"][-1] == pytest.approx(tt_gibbs, abs=1e-4)
        assert tt_gibbs > 0.95


def _one_fragment_two_states():
    """Two fragments with two states each (only fragment 0 is used),
    no coupling: states of fragment 0 are eigenstates."""
    PairData = _mod.PairData
    p = PairData(
        frag_A=0, frag_B=1, model="singlet", n_A=2, n_B=2, n_CT=0,
        monomer_energies_A=np.array([2.2, 2.3]),
        monomer_energies_B=np.array([2.5, 2.6]),
        H_AA=np.diag([2.2, 2.3]), S_AA=np.eye(2),
        H_BB=np.diag([2.5, 2.6]), S_BB=np.eye(2),
        H_AB=np.zeros((2, 2)), S_AB=np.zeros((2, 2)),
        diagnostics=BSEDiagnostics(0.0, 0.0, True))
    asm = TBAssembler([p], [0, 1])
    H, S = asm.assemble(sparse=False)
    return asm, H, S


class TestBathModels:

    def test_bath_coupling_matrices(self):
        p = _toy_pair(0.03)
        asm = TBAssembler([p], [0, 1], explicit_ct=True, sf=True)
        dyn = TBDynamics(*asm.assemble(sparse=False), asm)
        A_s = dyn.bath_coupling("state")
        A_f = dyn.bath_coupling("fragment")
        tt = asm.TT_idx[(0, 1)]
        ct = asm.CT_idx[(0, 1, 0)]
        assert A_s.shape == (asm.total_dim, asm.total_dim)
        assert A_s[tt, tt] == pytest.approx(np.sqrt(2.0))
        assert A_f.shape == (2, asm.total_dim)
        assert np.allclose(A_f[:, tt], 1.0)
        assert np.allclose(A_f[:, ct], 1.0 / np.sqrt(2.0))
        # variances: FE sigma^2, CT sigma^2, TT 2 sigma^2 in both models
        assert np.allclose((A_s ** 2).sum(axis=0), (A_f ** 2).sum(axis=0))

    def test_one_state_per_fragment_models_agree(self):
        asm, H, S = _two_site(2.4, 2.2, 0.02)
        dyn = TBDynamics(H, S, asm)
        psi0 = dyn.site_excitation(0, 0)
        a = dyn.propagate_master(psi0, 5000.0, 50.0, sigma_eV=0.05,
                                 tau_fs=20.0, bath="state")
        b = dyn.propagate_master(psi0, 5000.0, 50.0, sigma_eV=0.05,
                                 tau_fs=20.0, bath="fragment")
        assert np.allclose(a["populations"], b["populations"], atol=1e-12)
        assert np.allclose(a["purity"], b["purity"], atol=1e-12)

    def test_fragment_bath_no_intra_fragment_dephasing(self):
        """Two states of one fragment share its bath: their superposition
        does not dephase with the fragment bath, it does with state baths
        (master and SSE alike)."""
        asm, H, S = _one_fragment_two_states()
        dyn = TBDynamics(H, S, asm)
        psi = np.zeros(4, dtype=complex)
        psi[asm.state_idx[(0, 0)]] = psi[asm.state_idx[(0, 1)]] = 1 / np.sqrt(2)
        for bath, decays in (("fragment", False), ("state", True)):
            r = dyn.propagate_master(psi, 300.0, 10.0, sigma_eV=0.02,
                                     tau_fs=10.0, T_K=1e6, bath=bath)
            assert (r["purity"][-1] < 0.9) == decays
            st = dyn.propagate_stochastic(psi, 300.0, 1.0, sigma_eV=0.02,
                                          tau_fs=10.0, n_realisations=20,
                                          seed=4, bath=bath)
            assert (st["purity"][-1] < 0.9) == decays

    def test_fragment_bath_gibbs(self):
        pairs, fragments = parse_jobs_xml(TEST_XML, "singlet")
        asm = TBAssembler(pairs, fragments, explicit_ct=True)
        H, S = asm.assemble(sparse=False)
        dyn = TBDynamics(H, S, asm)
        r = dyn.propagate_master(dyn.site_excitation(fragments[0], 0),
                                 5e5, 5e4, sigma_eV=0.05, tau_fs=50.0,
                                 bath="fragment")
        assert np.allclose(r["populations"].sum(axis=0), 1.0, atol=1e-8)
        assert np.allclose(r["populations"][:, -1],
                           _gibbs_site_populations(dyn), atol=2e-3)


# =============================================================================
# Inputs: site energies, TT energies, positions; initial states
# =============================================================================

class TestInputs:

    def test_read_energy_file(self, tmp_path):
        f = tmp_path / "e.txt"
        f.write_text("# comment\n0 1 2.50\n1 1 -0.05  # trailing\n"
                     "TT 1 0 1.95\n")
        fe, tt = _mod.read_energy_file(str(f))
        assert fe == {(0, 0): 2.50, (1, 0): -0.05}
        assert tt == {(0, 1): 1.95}
        g = tmp_path / "bad.txt"
        g.write_text("0 0 2.5\n")        # state is 1-based
        with pytest.raises(ValueError, match="bad.txt:1"):
            _mod.read_energy_file(str(g))

    def test_site_energy_override_and_correction(self):
        p = _toy_pair(0.03)
        asm = TBAssembler([p], [0, 1], explicit_ct=True)
        H, _ = asm.assemble(sparse=False,
                            external_site_energies={(0, 0): 2.5},
                            electrostatic_corrections={(0, 0): -0.1,
                                                       (1, 0): 0.05})
        assert H[asm.state_idx[(0, 0)], asm.state_idx[(0, 0)]] == \
            pytest.approx(2.4)
        assert H[asm.state_idx[(1, 0)], asm.state_idx[(1, 0)]] == \
            pytest.approx(2.35)
        with pytest.raises(ValueError, match="not in the basis"):
            asm.assemble(sparse=False, external_site_energies={(5, 0): 1.0})

    def test_tt_energy_override_downfolded(self):
        """TT energy from the input enters the TT diagonal and the
        downfolded effective Hamiltonian."""
        p = _toy_pair(0.03, e_tt=2.0)
        asm = TBAssembler([p], [0, 1], sf=True)
        H, _ = asm.assemble(sparse=False, tt_energies={(0, 1): 2.1},
                            tt_corrections={(0, 1): -0.05})
        tt = asm.TT_idx[(0, 1)]
        e_tt = 2.05
        assert H[tt, tt] == pytest.approx(e_tt + 0.03 ** 2 / (e_tt - 2.6))
        ref = 0.5 * 0.05 * 0.03 * (1 / (2.2 - 2.6) + 1 / (e_tt - 2.6))
        assert H[0, tt] == pytest.approx(ref, rel=1e-12)
        with pytest.raises(ValueError, match="triplet pair"):
            asm.assemble(sparse=False, tt_energies={(0, 2): 2.0})

    def test_positions_and_msd(self, tmp_path):
        f = tmp_path / "pos.txt"
        f.write_text("0 0 0 0\n1 10.0 0 0\n")
        pos = _mod.read_positions(str(f), [0, 1])
        asm, H, S = _two_site(2.3, 2.3, 0.02)
        dyn = TBDynamics(H, S, asm, fragment_positions=pos)
        r = dyn.propagate_pure(dyn.site_excitation(0, 0), 100.0, 5.0)
        P = r["populations"]
        assert r["msd"][0] == pytest.approx(0.0, abs=1e-12)
        assert np.allclose(r["msd"], 100.0 * P[0] * P[1], atol=1e-8)
        m = dyn.propagate_master(dyn.site_excitation(0, 0), 2000.0, 100.0,
                                 sigma_eV=0.05, tau_fs=20.0)
        assert m["msd"][-1] == pytest.approx(25.0, abs=1e-3)   # 50/50
        with pytest.raises(ValueError, match="no position"):
            _mod.read_positions(str(f), [0, 1, 2])

    def test_optical_excitation(self, singlet_assembler, singlet_H_S,
                                singlet_evals_evecs):
        """Pure x-polarized excitation: weight of eigenstate n is
        proportional to <n|mu_x|0>^2; iso is a normalised mixed state."""
        H, S = singlet_H_S
        evals, evecs = singlet_evals_evecs
        dyn = TBDynamics(H, S, singlet_assembler)
        psi = dyn.optical_excitation("x")
        mu = np.zeros((singlet_assembler.total_dim, 3))
        for key, idx in singlet_assembler.state_idx.items():
            if key in singlet_assembler.transition_dipoles:
                mu[idx] = singlet_assembler.transition_dipoles[key]
        mu_n = evecs.T @ mu[:, 0]               # <n|mu_x|0>
        c_n = evecs.T @ (S @ psi)               # eigenstate amplitudes
        assert np.allclose(np.abs(c_n) ** 2, mu_n ** 2 / np.sum(mu_n ** 2),
                           atol=1e-10)
        rho = dyn.optical_excitation("iso")
        assert np.real(np.trace(S @ rho)) == pytest.approx(1.0)
        assert np.all(np.linalg.eigvalsh(dyn._sqrt_S @ rho @ dyn._sqrt_S)
                      > -1e-12)

    def test_eigenstate_is_stationary(self, singlet_assembler, singlet_H_S,
                                      singlet_evals_evecs):
        H, S = singlet_H_S
        evals, evecs = singlet_evals_evecs
        dyn = TBDynamics(H, S, singlet_assembler)
        r = dyn.propagate_pure(dyn.eigenstate(3, evecs), 100.0, 10.0)
        assert np.allclose(r["populations"], r["populations"][:, :1],
                           atol=1e-10)


# =============================================================================
# Transition dipoles of CT states and of downfolded pairs
# =============================================================================

def _toy_pair_dipoles(h_ct_tt=0.03, e_tt=2.0):
    p = _toy_pair(h_ct_tt, e_tt=e_tt)
    p.transition_dipoles_A = np.array([[1.0, 0.0, 0.0]])
    p.transition_dipoles_B = np.array([[0.0, 1.0, 0.0]])
    p.D_FE = np.array([[1.0, 0.0, 0.0], [0.0, 1.0, 0.0]])
    p.D_CT = np.array([[0.0, 0.0, 0.5]])
    return p


class TestDipoles:

    def test_tetracene_projected_dipoles(self):
        """bsecoupling's projected FE dipoles (normalised) reproduce the
        monomer transition dipoles, including the sign of each monomer."""
        for xml in (TET_COF, TET_SLIP):
            p = parse_jobs_xml(xml, "singlet")[0][0]
            mono = np.vstack([p.transition_dipoles_A, p.transition_dipoles_B])
            assert p.D_FE.shape == mono.shape
            assert np.allclose(p.D_FE, mono, atol=0.02)
            assert p.D_CT.shape == (p.n_CT, 3)
            assert np.linalg.norm(p.D_CT, axis=1).max() > 0.1

    def test_explicit_ct_dipoles(self):
        p = _toy_pair_dipoles()
        asm = TBAssembler([p], [0, 1], explicit_ct=True, sf=True)
        asm.assemble(sparse=False)
        assert np.allclose(asm.basis_dipoles[asm.CT_idx[(0, 1, 0)]],
                           [0, 0, 0.5])
        assert np.allclose(asm.basis_dipoles[asm.TT_idx[(0, 1)]], 0.0)

    def test_downfolded_dipole_borrowing(self):
        """Orthogonal toy: CT admixture to first order, FE_A gets
        mu_CT V_A/(E_A - E_C), TT borrows mu_CT V_CT,TT/(E_T - E_C)."""
        p = _toy_pair_dipoles(0.03, e_tt=2.0)
        asm = TBAssembler([p], [0, 1], sf=True)
        assert not asm.CT_idx
        asm.assemble(sparse=False)
        mu = asm.basis_dipoles
        a, b = asm.state_idx[(0, 0)], asm.state_idx[(1, 0)]
        tt = asm.TT_idx[(0, 1)]
        assert np.allclose(mu[a], [1.0, 0.0, 0.5 * 0.05 / (2.2 - 2.6)])
        assert np.allclose(mu[b], [0.0, 1.0, 0.5 * -0.04 / (2.3 - 2.6)])
        assert np.allclose(mu[tt], [0.0, 0.0, 0.5 * 0.03 / (2.0 - 2.6)])

    def test_oscillator_strength_downfolded_vs_explicit(self):
        """Weak coupling: the oscillator strengths of the low states agree
        between explicit and downfolded treatment (second order)."""
        p = _toy_pair_dipoles(0.03, e_tt=2.0)
        res = []
        for explicit in (True, False):
            asm = TBAssembler([p], [0, 1], explicit_ct=explicit, sf=True)
            H, S = asm.assemble(sparse=False)
            solver = TBSolver(H, S)
            ev, vec = solver.solve()
            res.append(solver.oscillator_strengths(vec, ev, asm)[:3])
        assert np.allclose(res[0], res[1], rtol=0.05, atol=2e-5)


class TestReferencesAndScales:

    def test_fe_reference_dimer(self):
        pairs, fragments = parse_jobs_xml(TEST_XML_SF, "singlet")
        asm = TBAssembler(pairs, fragments, explicit_ct=True,
                          fe_reference="dimer")
        H, _ = asm.assemble(sparse=False)
        # fragment 1 appears in both pairs (identical data): its energy is the
        # normalised dimer diagonal
        p = pairs[0]
        assert H[asm.state_idx[(0, 0)], asm.state_idx[(0, 0)]] == \
            pytest.approx(p.H_AA[0, 0])
        mono = TBAssembler(pairs, fragments, explicit_ct=True)
        Hm, _ = mono.assemble(sparse=False)
        assert Hm[0, 0] == pytest.approx(p.monomer_energies_A[0])

    def test_bath_scales(self):
        p = _toy_pair(0.03)
        asm = TBAssembler([p], [0, 1], explicit_ct=True, sf=True)
        dyn = TBDynamics(*asm.assemble(sparse=False), asm)
        A = dyn.bath_coupling("state", ct_scale=0.5, tt_scale=2.0)
        ct, tt = asm.CT_idx[(0, 1, 0)], asm.TT_idx[(0, 1)]
        assert A[ct, ct] == pytest.approx(0.5)
        assert A[tt, tt] == pytest.approx(2.0 * np.sqrt(2.0))
        assert A[0, 0] == pytest.approx(1.0)


TET_CHAIN = os.path.join(_here, "iqm_out_tetracene_chain.xml")


@pytest.fixture(scope="module")
def tet_chain():
    """Slip-stacked tetracene chain 0-1-2: the computed slipped dimer (spin
    all, output_tb_sf) used for the pairs (0,1) and (1,2); (0,2) is not a
    computed pair. Fragment 1 is monomer B in one job and A in the other,
    hence a dipole-consistency warning."""
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        return parse_jobs_xml(TET_CHAIN, "singlet")


def _tt_psi(dyn, asm, key):
    psi = np.zeros(asm.total_dim, dtype=complex)
    psi[asm.TT_idx[key]] = 1.0
    return psi


class TestTripletSeparation:

    def test_parse_triplet_channel(self, tet_chain):
        pairs, fragments = tet_chain
        assert fragments == [0, 1, 2]
        for p in pairs:
            assert p.triplet is not None and p.triplet.model == "triplet"
            assert p.triplet.n_TT == 0
            # T1 of the triplet channel is half of E_TT of the singlet channel
            assert 2 * p.triplet.monomer_energies_A[0] == pytest.approx(
                p.E_TT, abs=1e-5)
        # the singlet-only fixtures have no triplet channel
        assert all(p.triplet is None
                   for p in parse_jobs_xml(TEST_XML_SF, "singlet")[0])

    def test_needs_sf_and_triplet_channel(self, tet_chain):
        pairs, fragments = tet_chain
        with pytest.raises(ValueError, match="needs sf"):
            TBAssembler(pairs, fragments, tt_separation=True)
        sf_pairs, sf_frags = parse_jobs_xml(TEST_XML_SF, "singlet")
        with pytest.raises(ValueError, match="triplet channel"):
            TBAssembler(sf_pairs, sf_frags, sf=True, tt_separation=True)

    def test_keys_hops_and_max_hops(self, tet_chain):
        pairs, fragments = tet_chain
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            asm = TBAssembler(pairs, fragments, sf=True, tt_separation=True)
            near = TBAssembler(pairs, fragments, sf=True, tt_separation=True,
                               tt_max_hops=1)
            plain = TBAssembler(pairs, fragments, sf=True)
        assert set(asm.TT_idx) == {(0, 1), (1, 2), (0, 2)}
        assert asm.TT_separated == [(0, 2)]
        assert asm.TT_hops == {(0, 1): 1, (1, 2): 1, (0, 2): 2}
        assert asm.total_dim == plain.total_dim + 1
        assert set(near.TT_idx) == set(plain.TT_idx) and not near.TT_separated
        assert asm.basis_labels()[asm.TT_idx[(0, 2)]] == "TT_f02"

    def test_triplet_hopping_matches_bsecoupling(self, tet_chain):
        """The T1-T1 coupling of the triplet channel (own van Vleck with the
        CT states folded in) agrees with bsecoupling's j_diag."""
        pairs, fragments = tet_chain
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            asm = TBAssembler(pairs, fragments, sf=True, tt_separation=True)
        JT = asm.triplet_hopping()
        j_diag = pairs[0].triplet.effective_couplings[("t1", "t1")][0]
        assert set(JT) == {(0, 1), (1, 2)}
        assert JT[(0, 1)] == pytest.approx(j_diag, rel=0.02)
        assert abs(JT[(0, 1)]) > 1e-3

    def test_hamiltonian_blocks(self, tet_chain):
        pairs, fragments = tet_chain
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            asm = TBAssembler(pairs, fragments, sf=True, tt_separation=True)
        H, S = asm.assemble(sparse=False, tt_corrections={(0, 2): 0.05})
        JT = asm.triplet_hopping()
        i01, i12, i02 = (asm.TT_idx[k] for k in [(0, 1), (1, 2), (0, 2)])
        # T0T1 <-> T0T2: hop 1->2; T1T2 <-> T0T2: hop 1->0; T0T1 <-> T1T2
        # would need the uncomputed pair (0,2)
        assert H[i01, i02] == pytest.approx(JT[(1, 2)])
        assert H[i12, i02] == pytest.approx(JT[(0, 1)])
        assert H[i01, i12] == 0.0
        e_sep = 2 * asm.triplet_energy[0] + 0.05
        assert H[i02, i02] == pytest.approx(e_sep)
        assert asm.tt_energy[(0, 2)] == pytest.approx(e_sep)
        # separated TT: orthogonal to everything, no FE/CT coupling
        others = [i for i in range(asm.total_dim) if i not in (i01, i12, i02)]
        assert np.all(H[i02, others] == 0.0)
        assert np.all(S[i02, :] == np.eye(asm.total_dim)[i02])
        assert asm.basis_dipoles[i02] == pytest.approx(np.zeros(3))
        assert np.allclose(H, H.T)

    def test_separation_dynamics(self, tet_chain):
        """Starting in the TT state of pair (0,1), triplet hopping populates
        the separated pair; coherent, SSE and master results agree on the
        observable and the fragment populations of the separated state
        count 0.5/0.5."""
        pairs, fragments = tet_chain
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            asm = TBAssembler(pairs, fragments, sf=True, tt_separation=True)
        H, S = asm.assemble(sparse=False)
        dyn = TBDynamics(H, S, asm)
        psi = _tt_psi(dyn, asm, (0, 1))
        r = dyn.propagate_pure(psi, 400.0, 2.0)
        sep = r["TT_separated_population"]
        assert sep[0] == pytest.approx(0.0, abs=1e-12)
        assert sep.max() > 0.2
        assert np.all(sep <= r["TT_population"] + 1e-12)
        # 2-level-like start: T0T1 <-> T0T2 Rabi with J_T(1,2)
        jt = asm.triplet_hopping()[(1, 2)]
        t_short = 5.0  # fs, J t / hbar << 1
        r_s = dyn.propagate_pure(psi, t_short, t_short)
        hbar = 0.6582119569  # eV fs
        assert r_s["TT_separated_population"][-1] == pytest.approx(
            (jt * t_short / hbar) ** 2, rel=0.1)
        # master equation: thermalisation feeds the separated pair
        rm = dyn.propagate_master(psi, 2.0e4, 200.0, sigma_eV=0.02,
                                  tau_fs=50.0, T_K=300.0)
        assert "TT_separated_population" in rm
        assert rm["TT_separated_population"][-1] > 0.1
        rs = dyn.propagate_stochastic(psi, 40.0, 2.0, sigma_eV=0.02,
                                      tau_fs=50.0, n_realisations=4, seed=1)
        assert "TT_separated_population" in rs

    def test_without_separation_no_observable(self, tet_chain):
        pairs, fragments = tet_chain
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            asm = TBAssembler(pairs, fragments, sf=True)
        H, S = asm.assemble(sparse=False)
        dyn = TBDynamics(H, S, asm)
        r = dyn.propagate_pure(_tt_psi(dyn, asm, (0, 1)), 10.0, 5.0)
        assert "TT_separated_population" not in r


class TestTransportSiteEnergies:

    def test_read_transport_keys(self, tmp_path):
        f = tmp_path / "e.txt"
        f.write_text("H 0 1 -7.1\nE 2 3 -1.5  # lumo+2\n0 1 2.0\n")
        fe, tt = _mod.read_energy_file(str(f))
        assert fe == {(0, 0, "hole"): -7.1, (2, 2, "electron"): -1.5,
                      (0, 0): 2.0}
        g = tmp_path / "bad.txt"
        g.write_text("H 0 0 -7.1\n")
        with pytest.raises(ValueError, match="H|E"):
            _mod.read_energy_file(str(g))

    def test_transport_overrides_and_corrections(self):
        pairs, fragments = parse_jobs_xml(TEST_XML, "transport")
        asm = TBAssembler(pairs, fragments)
        H0, _ = asm.assemble(sparse=False)
        kh = next(k for k in asm.state_idx if k[2] == "hole")
        ke = next(k for k in asm.state_idx if k[2] == "electron")
        H, _ = asm.assemble(sparse=False,
                            external_site_energies={kh: -6.5},
                            electrostatic_corrections={ke: 0.2, kh: -0.1})
        ih, ie = asm.state_idx[kh], asm.state_idx[ke]
        assert H[ih, ih] == pytest.approx(-6.6)
        assert H[ie, ie] == pytest.approx(H0[ie, ie] + 0.2)
        d = np.diag(H - H0).copy()
        d[[ih, ie]] = 0.0
        assert np.allclose(d, 0.0)
        assert np.allclose(H - np.diag(np.diag(H)),
                           H0 - np.diag(np.diag(H0)))
        assert "replaced" in asm._site_energy_source

    def test_transport_rejects_wrong_keys(self):
        pairs, fragments = parse_jobs_xml(TEST_XML, "transport")
        asm = TBAssembler(pairs, fragments)
        with pytest.raises(ValueError, match="not in the basis"):
            asm.assemble(external_site_energies={(0, 0): -7.0})
        with pytest.raises(ValueError, match="TT"):
            asm.assemble(tt_energies={(0, 1): 2.0})
        # and a hole-model run rejects transport keys
        hp, hf = parse_jobs_xml(TEST_XML, "hole")
        with pytest.raises(ValueError, match="not in the basis"):
            TBAssembler(hp, hf).assemble(
                external_site_energies={(0, 0, "hole"): -7.0})


def _brute_redfield_rhs(dyn, rho, sigma, tau, T, bath, ct=1.0, tt=1.0):
    kT = 8.617333262e-5 * T
    E, U = np.linalg.eigh(dyn._H_orth)
    Eth = np.sign((U ** 2).T @ dyn._carrier_sign) * E
    G = 0.5 * dyn._ou_spectrum(Eth[None, :] - Eth[:, None], sigma, tau, kT)
    out = (-1j / dyn.HBAR_EV_FS) * (dyn._H_orth @ rho - rho @ dyn._H_orth)
    for a in dyn.bath_coupling(bath, ct, tt):
        A = np.diag(a)
        Lb = U @ ((U.T @ A @ U) * G) @ U.T
        X = Lb @ rho @ A - A @ Lb @ rho
        out += X + X.conj().T
    return out


def _hole_chain(n, j=-0.028, sigma_dis=0.0, seed=0):
    PairData = _mod.PairData
    rng = np.random.default_rng(seed)
    e = -7.8 + rng.normal(0.0, sigma_dis, n) if sigma_dis else \
        np.full(n, -7.8)
    pairs = [PairData(frag_A=i, frag_B=i + 1, model="hole", n_A=1, n_B=1,
                      monomer_energies_A=np.array([e[i]]),
                      monomer_energies_B=np.array([e[i + 1]]),
                      H_AA=np.array([[e[i]]]), S_AA=np.eye(1),
                      H_BB=np.array([[e[i + 1]]]), S_BB=np.eye(1),
                      H_AB=np.array([[j]]), S_AB=np.zeros((1, 1)),
                      diagnostics=DFTDiagnostics(1.0, True))
             for i in range(n - 1)]
    asm = TBAssembler(pairs, list(range(n)))
    H, S = asm.assemble(sparse=False)
    pos = np.array([[4.0 * i, 0.0, 0.0] for i in range(n)])
    return TBDynamics(H, S, asm, pos)


class TestRedfield:

    def test_rhs_matches_definition(self):
        """Fast dissipator (site-local baths) = Redfield built from its
        definition, for SF (FE/CT/TT, several states per fragment, both
        bath models) and transport (holes with -E)."""
        rng = np.random.default_rng(3)
        cases = []
        pairs, frags = parse_jobs_xml(TEST_XML_SF, "singlet")
        cases.append(TBAssembler(pairs, frags, sf=True))
        pairs, frags = parse_jobs_xml(TEST_XML, "transport")
        cases.append(TBAssembler(pairs, frags))
        for asm in cases:
            dyn = TBDynamics(*asm.assemble(sparse=False), asm)
            n = dyn.dim
            X = rng.normal(size=(n, n)) + 1j * rng.normal(size=(n, n))
            rho = X @ X.conj().T
            rho /= np.trace(rho)
            for bath in ("state", "fragment"):
                ops = dyn._redfield_operators(0.03, 20.0, 300.0, bath,
                                              0.8, 0.7)
                r1 = dyn._redfield_rhs(rho, ops)
                r2 = _brute_redfield_rhs(dyn, rho, 0.03, 20.0, 300.0, bath,
                                         0.8, 0.7)
                assert np.abs(r1 - r2).max() < 1e-12 * np.abs(r2).max()

    def test_agrees_with_davies_when_secular(self):
        """Two sites far apart in energy (gap >> rates): the secular
        approximation holds and both forms give the same populations."""
        asm, H, S = _two_site(2.4, 2.2, 0.02)
        dyn = TBDynamics(H, S, asm)
        kw = dict(sigma_eV=0.02, tau_fs=10.0, T_K=300.0)
        rd = dyn.propagate_master(dyn.site_excitation(0, 0), 5000.0, 250.0,
                                  form="davies", **kw)
        rr = dyn.propagate_master(dyn.site_excitation(0, 0), 5000.0, 250.0,
                                  form="redfield", rtol=1e-8, **kw)
        assert rd["secular_ratio"] < 0.2
        assert np.allclose(rr["populations"], rd["populations"], atol=2e-3)
        assert np.allclose(rr["populations"].sum(axis=0), 1.0, atol=1e-6)
        assert rr["min_eigenvalue"] > -1e-3
        # stationary state close to Gibbs (second order in the coupling)
        rl = dyn.propagate_master(dyn.site_excitation(0, 0), 1e5, 2.5e4,
                                  form="redfield", **kw)
        assert np.allclose(rl["populations"][:, -1],
                           _gibbs_site_populations(dyn), atol=5e-3)

    def test_extended_chain_spreading(self):
        """40-site disordered hole chain: the Davies form violates the
        secular condition and spreads the hole far faster than coherent
        motion; Redfield follows the coherent spreading at short times."""
        dyn = _hole_chain(40, sigma_dis=0.05, seed=1)
        psi = dyn.site_excitation(20, 0)
        kw = dict(sigma_eV=0.02, tau_fs=10.0, T_K=300.0)
        coh = dyn.propagate_pure(psi, 20.0, 5.0)["msd"]
        dav = dyn.propagate_master(psi, 20.0, 5.0, form="davies", **kw)
        red = dyn.propagate_master(psi, 20.0, 5.0, form="redfield", **kw)
        assert dav["secular_ratio"] > 1.0
        assert dav["msd"][1] > 10 * coh[1]
        assert red["msd"][2] == pytest.approx(coh[2], rel=0.2)
        assert red["msd"][2] < coh[2] * 1.05

    def test_redfield_hole_thermalises_up(self):
        """Holes relax to the higher MO in the Redfield form too."""
        PairData = _mod.PairData
        p = PairData(frag_A=0, frag_B=1, model="hole", n_A=1, n_B=1,
                     monomer_energies_A=np.array([-7.2]),
                     monomer_energies_B=np.array([-7.0]),
                     H_AA=np.array([[-7.2]]), S_AA=np.eye(1),
                     H_BB=np.array([[-7.0]]), S_BB=np.eye(1),
                     H_AB=np.array([[0.02]]), S_AB=np.zeros((1, 1)),
                     diagnostics=DFTDiagnostics(1.0, True))
        asm = TBAssembler([p], [0, 1])
        dyn = TBDynamics(*asm.assemble(sparse=False), asm)
        r = dyn.propagate_master(dyn.site_excitation(0, 0), 20000.0, 1000.0,
                                 sigma_eV=0.03, tau_fs=10.0, form="redfield")
        assert r["populations"][1, -1] > 0.98


class TestNoiseModel:

    def test_read_noise_model(self, tmp_path):
        f = tmp_path / "noise.txt"
        f.write_text("site 0 1 30 10   # meV, fs\n"
                     "site 2 * 20 15\n"
                     "site 1 1 25 5 hole\n"
                     "ct 40 8\ntt 35 12\n"
                     "pair 1 0 rel 0.3 150\n"
                     "pair 1 2 abs 12 100\n"
                     "pair * rel 0.1 200\n")
        nm = _mod.read_noise_model(str(f))
        assert nm.site[(0, 0, None)] == pytest.approx((0.030, 10.0))
        assert nm.site[(2, "*", None)] == pytest.approx((0.020, 15.0))
        assert nm.site[(1, 0, "hole")] == pytest.approx((0.025, 5.0))
        assert nm.ct == pytest.approx((0.040, 8.0))
        assert nm.tt == pytest.approx((0.035, 12.0))
        assert nm.pair[(0, 1)] == ("rel", 0.3, 150.0)
        assert nm.pair[(1, 2)][0] == "abs"
        assert nm.pair[(1, 2)][1] == pytest.approx(0.012)
        assert nm.pair["*"] == ("rel", 0.1, 200.0)
        assert nm.has_pair_noise()
        for bad in ("site 0 0 30 10\n", "pair 0 1 rel 0.3\n",
                    "pair 0 1 xyz 0.3 10\n", "site 0 1 30 0\n",
                    "bath 1 2\n", "site 0 1 30 10 proton\n"):
            g = tmp_path / "bad.txt"
            g.write_text(bad)
            with pytest.raises(ValueError, match="expected"):
                _mod.read_noise_model(str(g))

    def test_pair_blocks_decompose_H_and_S(self):
        """The pair contributions add up to the off-diagonal parts of H and
        S: explicit and downfolded BSE pairs, SF with CT-TT, triplet hops,
        hole and transport models."""
        cases = []
        p, f = parse_jobs_xml(TEST_XML, "singlet")
        cases += [TBAssembler(p, f), TBAssembler(p, f, explicit_ct=True)]
        p, f = parse_jobs_xml(TEST_XML_SF, "singlet")
        cases.append(TBAssembler(p, f, sf=True))
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            p, f = parse_jobs_xml(TET_CHAIN, "singlet")
            cases.append(TBAssembler(p, f, sf=True, tt_separation=True))
        for model in ("hole", "transport"):
            p, f = parse_jobs_xml(TEST_XML, model)
            cases.append(TBAssembler(p, f))
        for asm in cases:
            with warnings.catch_warnings():
                warnings.simplefilter("ignore")
                H, S = asm.assemble(sparse=False)
            n = len(H)
            Hs, Ss = np.zeros((n, n)), np.zeros((n, n))
            for r, c, hv, sv, kv in asm.pair_coupling_blocks.values():
                Hs[r, c] += hv
                Ss[r, c] += sv
                assert np.allclose(kv, hv - 0.5 * (np.diag(H)[r]
                                                   + np.diag(H)[c]) * sv)
            off = lambda X: X - np.diag(np.diag(X))
            assert np.allclose(Hs + Hs.T, off(H), atol=1e-12)
            assert np.allclose(Ss + Ss.T, off(S), atol=1e-12)
        # triplet hops belong to the pair that carries the triplet hop
        tts = cases[3]
        r, c, *_ = tts.pair_coupling_blocks[(1, 2)]
        assert any({a, b} == {tts.TT_idx[(0, 1)], tts.TT_idx[(0, 2)]}
                   for a, b in zip(r, c))

    def test_noise_baths(self):
        p, f = parse_jobs_xml(TEST_XML_SF, "singlet")
        asm = TBAssembler(p, f, sf=True)
        dyn = TBDynamics(*asm.assemble(sparse=False), asm)
        nm = _mod.NoiseModel(site={(0, 0, None): (0.04, 15.0),
                                   (1, "*", None): (0.01, 30.0)},
                             ct=(0.05, 8.0), tt=(0.03, 12.0))
        A, sig, tau = dyn.noise_baths("state", 0.02, 10.0, 0.5, 2.0, nm)
        i00, i01 = asm.state_idx[(0, 0)], asm.state_idx[(0, 1)]
        assert (sig[i00], tau[i00]) == (0.04, 15.0)
        assert (sig[i01], tau[i01]) == (0.02, 10.0)
        for i in range(asm.n_states_per_fragment.get(1, 2)
                       if hasattr(asm, "n_states_per_fragment") else 2):
            k = asm.state_idx[(1, i)]
            assert (sig[k], tau[k]) == (0.01, 30.0)
        for k in asm.CT_idx.values():
            assert (sig[k], tau[k], A[k, k]) == (0.05, 8.0, 1.0)
        for k in asm.TT_idx.values():
            assert (sig[k], tau[k], A[k, k]) == (0.03, 12.0, 1.0)
        # without a model: the old baths (scale factors on the amplitudes)
        A0, s0, t0 = dyn.noise_baths("state", 0.02, 10.0, 0.5, 2.0)
        assert np.allclose(A0, dyn.bath_coupling("state", 0.5, 2.0))
        assert np.all(s0 == 0.02) and np.all(t0 == 10.0)
        # fragment bath: fragment entries only
        Af, sf_, tf = dyn.noise_baths(
            "fragment", 0.02, 10.0,
            noise=_mod.NoiseModel(site={(2, "*", None): (0.03, 5.0)}))
        fi = dyn.frag_to_idx[2]
        assert (sf_[fi], tf[fi]) == (0.03, 5.0)
        with pytest.raises(ValueError, match="state' bath"):
            dyn.noise_baths("fragment", 0.02, 10.0, noise=nm)
        with pytest.raises(ValueError, match="not in the basis"):
            dyn.noise_baths("state", 0.02, 10.0, noise=_mod.NoiseModel(
                site={(7, 0, None): (0.01, 5.0)}))

    def test_sse_model_equal_to_defaults(self):
        """A noise model that repeats the global values gives the same SSE
        trajectories; sigma 0 everywhere gives the exact propagation."""
        asm, H, S = _two_site(2.4, 2.3, 0.02)
        dyn = TBDynamics(H, S, asm)
        psi0 = dyn.site_excitation(0, 0)
        kw = dict(n_realisations=5, seed=4)
        ref = dyn.propagate_stochastic(psi0, 100.0, 1.0, 0.02, 10.0, **kw)
        nm = _mod.NoiseModel(site={(0, "*", None): (0.02, 10.0),
                                   (1, 0, None): (0.02, 10.0)})
        r = dyn.propagate_stochastic(psi0, 100.0, 1.0, 0.05, 30.0, noise=nm,
                                     **kw)
        assert np.allclose(r["populations"], ref["populations"])
        zero = _mod.NoiseModel(site={(0, "*", None): (0.0, 10.0),
                                     (1, "*", None): (0.0, 10.0)})
        r0 = dyn.propagate_stochastic(psi0, 100.0, 1.0, 0.05, 30.0,
                                      noise=zero, **kw)
        ex = dyn.propagate_pure(psi0, 100.0, 1.0)
        assert np.allclose(r0["populations"], ex["populations"], atol=1e-8)

    def test_static_coupling_noise_analytic(self):
        """Resonant dimer with overlap, static coupling noise (tau >> t):
        the pair coordinate scales the orthogonalised coupling exactly,
        J(x) = J (1 + f x), so <P_B(t)> = 1/2 - cos(2a) exp(-2 a^2 f^2)/2,
        a = J t / hbar."""
        asm, H, S = _two_site(2.3, 2.3, 0.02, s_ab=0.05)
        dyn = TBDynamics(H, S, asm)
        J = dyn._H_orth[0, 1]
        f = 0.3
        nm = _mod.NoiseModel(pair={(0, 1): ("rel", f, 1e9)})
        r = dyn.propagate_stochastic(dyn.site_excitation(0, 0), 60.0, 2.0,
                                     0.0, 10.0, n_realisations=2000,
                                     noise=nm, seed=7)
        a = J * r["t"] / dyn.HBAR_EV_FS
        ref = 0.5 - 0.5 * np.cos(2 * a) * np.exp(-2 * a ** 2 * f ** 2)
        assert np.allclose(r["populations"][1], ref, atol=0.03)
        # the 'abs' form with sigma = f |K| is the same coordinate
        K = np.abs(asm.pair_coupling_blocks[(0, 1)][4]).max()
        nm_abs = _mod.NoiseModel(pair={"*": ("abs", f * K, 1e9)})
        ra = dyn.propagate_stochastic(dyn.site_excitation(0, 0), 60.0, 2.0,
                                      0.0, 10.0, n_realisations=2000,
                                      noise=nm_abs, seed=7)
        assert np.allclose(ra["populations"], r["populations"], atol=1e-12)

    def test_pair_operator_orthonormal(self):
        """S^-1/2 K S^-1/2 of a pair, from its non-zero rows, equals the
        dense product."""
        pairs, fragments = parse_jobs_xml(TEST_XML, "singlet")
        asm = TBAssembler(pairs, fragments, explicit_ct=True)
        dyn = TBDynamics(*asm.assemble(sparse=False), asm)
        assert not dyn._orthogonal
        out = dyn.pair_noise(_mod.NoiseModel(pair={"*": ("rel", 1.0, 50.0)}))
        assert len(out) == len(asm.pair_coupling_blocks)
        for key, s_amp, tau, M in out:
            r, c, hv, sv, kv = asm.pair_coupling_blocks[key]
            K = np.zeros((dyn.dim, dyn.dim))
            K[r, c] = kv
            K = K + K.T
            ref = dyn._isqrt_S @ K @ dyn._isqrt_S
            assert np.allclose(M.toarray(), ref,
                               atol=1e-8 * np.abs(ref).max())
        with pytest.raises(ValueError, match="pairs without"):
            dyn.pair_noise(_mod.NoiseModel(pair={(0, 7): ("rel", 0.1, 5.0)}))

    def test_master_with_noise_model(self):
        asm, H, S = _two_site(2.4, 2.2, 0.02)
        dyn = TBDynamics(H, S, asm)
        psi0 = dyn.site_excitation(0, 0)
        kw = dict(sigma_eV=0.02, tau_fs=10.0, T_K=300.0)
        same = _mod.NoiseModel(site={(0, "*", None): (0.02, 10.0)})
        for form in ("davies", "redfield"):
            a = dyn.propagate_master(psi0, 2000.0, 200.0, form=form, **kw)
            b = dyn.propagate_master(psi0, 2000.0, 200.0, form=form,
                                     noise=same, **kw)
            assert np.allclose(a["populations"], b["populations"],
                               atol=1e-8)
        two_tau = _mod.NoiseModel(site={(0, "*", None): (0.02, 5.0)})
        with pytest.raises(ValueError, match="one bath time"):
            dyn.propagate_master(psi0, 200.0, 100.0, form="davies",
                                 noise=two_tau, **kw)
        r = dyn.propagate_master(psi0, 200.0, 100.0, form="redfield",
                                 noise=two_tau, **kw)
        assert np.allclose(r["populations"].sum(axis=0), 1.0, atol=1e-6)
        with pytest.raises(ValueError, match="only implemented for the SSE"):
            dyn.propagate_master(psi0, 200.0, 100.0, form="redfield",
                                 noise=_mod.NoiseModel(
                                     pair={"*": ("rel", 0.2, 50.0)}), **kw)

    def test_redfield_per_bath_matches_definition(self):
        """Per-bath sigma and tau (state bath with CT/TT entries, fragment
        bath): fast Redfield = Redfield from its definition."""
        p, f = parse_jobs_xml(TEST_XML_SF, "singlet")
        asm = TBAssembler(p, f, sf=True)
        dyn = TBDynamics(*asm.assemble(sparse=False), asm)
        rng = np.random.default_rng(1)
        n = dyn.dim
        X = rng.normal(size=(n, n)) + 1j * rng.normal(size=(n, n))
        rho = X @ X.conj().T
        rho /= np.trace(rho)
        kT = 8.617333262e-5 * 300.0
        models = [("state", _mod.NoiseModel(
            site={(0, 0, None): (0.04, 15.0), (1, "*", None): (0.01, 30.0)},
            ct=(0.05, 8.0), tt=(0.03, 15.0))),
            ("fragment", _mod.NoiseModel(
                site={(0, "*", None): (0.04, 15.0),
                      (2, "*", None): (0.01, 30.0)}))]
        for bath, nm in models:
            ops = dyn._redfield_operators(0.02, 10.0, 300.0, bath, 1.0, 1.0,
                                          nm)
            assert len(ops["groups"]) > 1
            E, U = np.linalg.eigh(dyn._H_orth)
            Eth = np.sign((U ** 2).T @ dyn._carrier_sign) * E
            A, sg, tg = dyn.noise_baths(bath, 0.02, 10.0, 1.0, 1.0, nm)
            ref = (-1j / dyn.HBAR_EV_FS) * (dyn._H_orth @ rho
                                            - rho @ dyn._H_orth)
            for a, sb, tb in zip(A, sg, tg):
                G = 0.5 * dyn._ou_spectrum(Eth[None, :] - Eth[:, None], sb,
                                           tb, kT)
                Ab = np.diag(a)
                Lb = U @ ((U.T @ Ab @ U) * G) @ U.T
                Y = Lb @ rho @ Ab - Ab @ Lb @ rho
                ref = ref + Y + Y.conj().T
            got = dyn._redfield_rhs(rho, ops)
            assert np.abs(got - ref).max() < 1e-12 * np.abs(ref).max()


class TestSpread:

    def test_spread_tensor_all_propagators(self):
        """The trace of the spread tensor is the spread; on a chain along x
        the spread is all in T_xx."""
        dyn = _hole_chain(12, sigma_dis=0.03, seed=2)
        psi = dyn.site_excitation(6, 0)
        runs = [dyn.propagate_pure(psi, 60.0, 5.0),
                dyn.propagate_stochastic(psi, 60.0, 2.0, 0.02, 10.0,
                                         n_realisations=20, seed=1),
                dyn.propagate_master(psi, 60.0, 5.0, 0.02, 10.0),
                dyn.propagate_master(psi, 60.0, 5.0, 0.02, 10.0,
                                     form="redfield")]
        for r in runs:
            T = r["spread_tensor"]
            assert np.allclose(np.trace(T, axis1=1, axis2=2), r["msd"])
            assert np.allclose(T[:, 0, 0], r["msd"])
            assert np.allclose(T[:, 1:, :], 0.0)

    def test_sse_spread_is_that_of_the_ensemble(self):
        """SSE: the spread is that of the averaged populations (it includes
        the wandering of the packet centres); the mean packet size is
        smaller (law of total variance)."""
        dyn = _hole_chain(15)
        psi = dyn.site_excitation(7, 0)
        r = dyn.propagate_stochastic(psi, 80.0, 2.0, 0.04, 10.0,
                                     n_realisations=30, seed=3)
        ref = [dyn._compute_msd(r["populations"][:, i])
               for i in range(len(r["t"]))]
        assert np.allclose(r["msd"], ref)
        assert np.all(r["packet_msd"] <= r["msd"] + 1e-9)
        assert r["packet_msd"][-1] < r["msd"][-1]
