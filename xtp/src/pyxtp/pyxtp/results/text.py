"""Plain-text tables of orb files, for a terminal."""

from __future__ import annotations

from .orbfile import OrbFile


def describe(orb: OrbFile, threshold: float = 0.05) -> str:
    """Summary, frontier levels and excitations of a file."""
    a = orb.attributes
    out = [str(orb.path),
           f"  {orb.formula}, charge {a.get('charge', 0)}, multiplicity "
           f"{a.get('spin', 1)}, {orb.functional}/{orb.basis.name}"
           f"{', ' + orb.gw_method if orb.gw_method else ''}",
           f"  E(DFT) = {orb.total_energy:.6f} Ha"
           + (f", <S^2> = {orb.reference_s2:.4f}" if orb.unrestricted
              else "")]
    out.append(f"\n  {'level':>14} {'KS (eV)':>10} {'QP (eV)':>10}")
    for spin in orb.spins:
        n, qp = orb.occupied(spin), orb.gw_energies(spin)
        for i in range(max(0, n - 3), min(n + 3, len(orb.ks[spin]))):
            k = i - orb.qpmin
            e = (f"{qp[k]:10.3f}" if qp is not None and 0 <= k < len(qp)
                 else " " * 9 + "-")
            out.append(f"  {orb.level_name(i, spin):>14} "
                       f"{orb.ks[spin][i]:10.3f} {e}")
    for states in orb.states.values():
        f, s2 = states.oscillator_strengths, states.s2
        out.append(f"\n  {states.title}\n  {'#':>4} {'E (eV)':>9} "
                   f"{'f':>8} {'<S^2>':>7} {'sym':>5}  transitions")
        for i, energy in enumerate(states.energies):
            main = ", ".join(f"{t.label} {100 * t.weight:.0f}%" for t in
                             states.transitions(i, threshold)[:3])
            out.append(
                f"  {i + 1:4d} {energy:9.4f} "
                + (f"{f[i]:8.4f} " if f is not None else f"{'-':>8} ")
                + (f"{s2[i]:7.3f} " if s2 is not None else f"{'-':>7} ")
                + f"{states.symmetry[i] or '-':>5}  {main}")
    return "\n".join(out)
