"""Which particles carry the single-precision force deviation of a Drude package? (issue #73, proposal P1, README §8)

    python force_breakdown.py RUN_TOML OUT_DIR [--reference-dir DIR] [--platforms Reference,CPU] [--top 20]

RUN_TOML names the package and the provider settings (as in precision_terms.py). Configurations: `relaxed` (the
package positions with the Drude particles relaxed, as a run starts) and, with `--reference-dir`, `reference` (the
conformance configuration of that run's `out/backend-reference`). Platforms as in precision_terms.py; Reference first.

For every other platform, configuration and term set (all forces; the PME direct-space group alone), the force
deviation from Reference of every particle, and for each core-own-Drude pair its split into
- the net part, dF_core + dF_Drude: what acts on the atom (the bridge's `atom_forces` sums the two);
- the relative part, (m_core dF_Drude - m_Drude dF_core) / (m_core + m_Drude): what acts only on the separation, and
  the static displacement it would cause, |relative part| / k with the pair's spring k.
Atoms without a Drude particle have only a net part. Deviations are relative to the largest force component of the
Reference forces of the configuration, as in precision_terms.py and the conformance check. Nothing here changes the
model, a tolerance or a reading of README §4: it says where a deviation sits.

Writes OUT_DIR/force_breakdown.json and prints a summary and the particles with the largest deviation.
"""

from __future__ import annotations

import argparse
import json
import tomllib
from pathlib import Path

import numpy as np

RECIPROCAL_GROUP = 31


def decompose(df: np.ndarray, masses: np.ndarray, n_atoms: int, cores: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """Per atom the net force deviation (core plus its Drude particle), per Drude pair the relative part.

    df: (n_particles, 3), the Drude particles after the atoms in the order of their cores (ucmd_bridge.drude).
    masses: (n_particles,) amu. cores: the core atom of each Drude particle."""
    net = np.array(df[:n_atoms], dtype=float)
    drudes = n_atoms + np.arange(len(cores))
    net[cores] += df[drudes]
    mc, md = masses[cores, None], masses[drudes, None]
    rel = (mc * df[drudes] - md * df[cores]) / (mc + md)
    return net, rel


def row_max(a: np.ndarray) -> np.ndarray:
    """Largest absolute component per row (the measure of precision_terms.py, per particle)."""
    return np.abs(a).max(axis=1) if len(a) else np.zeros(0)


def breakdown(df, f_ref, masses, top, x, n_top: int) -> dict:
    """The split of one deviation field df against the Reference forces f_ref of the same configuration."""
    n = top.n_atoms
    d = top.drude
    cores = np.asarray(d.atom, dtype=int) if d is not None else np.zeros(0, dtype=int)
    fmax = float(np.abs(f_ref).max())
    net, rel = decompose(df, masses, n, cores)
    k = np.asarray(d.k_kjmol_nm2, dtype=float) if d is not None else np.zeros(0)
    shift = np.linalg.norm(rel, axis=1) / k if len(k) else np.zeros(0)
    dist = np.linalg.norm(x[n + np.arange(len(cores))] - x[cores], axis=1) if len(cores) else np.zeros(0)
    pair_of = {int(c): j for j, c in enumerate(cores)}
    per = row_max(df) / fmax

    def who(p: int) -> dict:
        atom = p if p < n else int(cores[p - n])
        j = pair_of.get(atom)
        mol = int(top.molecule_index[atom])
        out = {
            "particle": p,
            "kind": "drude" if p >= n else ("core" if j is not None else "atom"),
            "atom": atom,
            "atom_type": top.atom_type[atom] if top.atom_type else "",
            "molecule_type": top.molecule_type[mol] if top.molecule_type else "",
            "deviation_relative": float(per[p]),
            "net_relative": float(row_max(net[atom : atom + 1])[0] / fmax),
        }
        if j is not None:
            out |= {
                "relative_part_relative": float(row_max(rel[j : j + 1])[0] / fmax),
                "core_drude_distance_nm": float(dist[j]),
                "static_shift_nm": float(shift[j]),
            }
        return out

    by_type: dict[str, float] = {}
    for p in range(len(per)):
        atom = p if p < n else int(cores[p - n])
        key = top.molecule_type[int(top.molecule_index[atom])] if top.molecule_type else ""
        by_type[key] = max(by_type.get(key, 0.0), float(per[p]))
    worst_pair = int(np.argmax(shift)) if len(shift) else None
    return {
        "largest_force_reference": fmax,
        "max_particle_relative": float(per.max()),
        "max_net_relative": float(row_max(net).max() / fmax),
        "max_relative_part_relative": float(row_max(rel).max() / fmax) if len(rel) else 0.0,
        "max_static_shift_nm": float(shift.max()) if len(shift) else 0.0,
        "core_drude_distance_at_max_shift_nm": float(dist[worst_pair]) if worst_pair is not None else None,
        "core_drude_distance_nm": [float(dist.min()), float(dist.mean()), float(dist.max())] if len(dist) else None,
        "max_particle_relative_by_molecule_type": by_type,
        "top": [who(int(p)) for p in np.argsort(-per)[:n_top]],
    }


def main() -> None:
    import openmm as mm
    from openmm import unit
    from ucmd_bridge.drude import relax_drudes, start_positions
    from ucmd_bridge.model import NonbondedSettings, build_system
    from ucmd_bridge.package import load

    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("run_toml", type=Path)
    ap.add_argument("out_dir", type=Path)
    ap.add_argument("--reference-dir", type=Path)
    ap.add_argument("--platforms", default="Reference,CPU")
    ap.add_argument("--top", type=int, default=20)
    args = ap.parse_args()
    specs = args.platforms.split(",")
    if specs[0] != "Reference":
        raise SystemExit("--platforms must start with Reference")

    plan = tomllib.loads(args.run_toml.read_text())
    top = load(args.run_toml.parent / plan["system"])
    if top.drude is None:
        raise SystemExit("the package has no Drude particles")
    system, _ = build_system(top, NonbondedSettings.from_provider(plan["providers"][0]))
    direct = None
    for k in range(system.getNumForces()):
        force = system.getForce(k)
        force.setForceGroup(k)
        if isinstance(force, mm.NonbondedForce):
            force.setReciprocalSpaceForceGroup(RECIPROCAL_GROUP)
            direct = k
    masses = np.array([system.getParticleMass(i).value_in_unit(unit.dalton) for i in range(system.getNumParticles())])

    cell_pkg = np.asarray(top.cell_nm, dtype=float)
    configs = {
        "relaxed": (relax_drudes(system, top, start_positions(top, top.positions_nm), "CPU", cell_pkg), cell_pkg)
    }
    if args.reference_dir:
        ref = json.loads((args.reference_dir / "reference.json").read_text())
        configs["reference"] = (np.load(args.reference_dir / "positions.npy"), np.asarray(ref["cell_nm"], dtype=float))

    def context(spec: str) -> mm.Context:
        name, _, precision = spec.partition(":")
        props = {"Precision": precision} if precision else {}
        return mm.Context(system, mm.VerletIntegrator(0.001), mm.Platform.getPlatformByName(name), props)

    def forces(c: mm.Context, x, cell, groups) -> np.ndarray:
        c.setPeriodicBoxVectors(*(mm.Vec3(*row) for row in cell))
        c.setPositions(x)
        kw = {} if groups is None else {"groups": set(groups)}
        f = c.getState(getForces=True, **kw).getForces(asNumpy=True)
        return np.asarray(f.value_in_unit(unit.kilojoule_per_mole / unit.nanometer))

    contexts = {s: context(s) for s in specs}
    terms = {"all": None, "pme_direct": [direct]}
    result = {"openmm": mm.__version__, "run_toml": str(args.run_toml), "particles": system.getNumParticles()}
    result["configs"] = {}
    for cname, (x, cell) in configs.items():
        f_ref_all = forces(contexts["Reference"], x, cell, None)
        out = {}
        for spec in specs[1:]:
            out[spec] = {}
            for tname, groups in terms.items():
                fr = f_ref_all if groups is None else forces(contexts["Reference"], x, cell, groups)
                df = forces(contexts[spec], x, cell, groups) - fr
                out[spec][tname] = breakdown(df, f_ref_all, masses, top, np.asarray(x), args.top)
        result["configs"][cname] = out

    args.out_dir.mkdir(parents=True, exist_ok=True)
    (args.out_dir / "force_breakdown.json").write_text(json.dumps(result, indent=1) + "\n")
    for cname, out in result["configs"].items():
        for spec, by_term in out.items():
            for tname, b in by_term.items():
                print(
                    f"\n== {cname}, {spec}, {tname}: particle {b['max_particle_relative']:.1e}, net on atoms"
                    f" {b['max_net_relative']:.1e}, relative part {b['max_relative_part_relative']:.1e},"
                    f" largest static shift {b['max_static_shift_nm']:.1e} nm (at core-Drude distance"
                    f" {b['core_drude_distance_at_max_shift_nm']:.1e} nm)"
                )
                print(
                    "   by molecule type:",
                    {k: f"{v:.1e}" for k, v in b["max_particle_relative_by_molecule_type"].items()},
                )
                for t in b["top"][:10]:
                    extra = (
                        f" rel {t['relative_part_relative']:.1e} d {t['core_drude_distance_nm']:.1e} nm"
                        if "core_drude_distance_nm" in t
                        else ""
                    )
                    print(
                        f"   {t['kind']:<5s} {t['particle']:6d} {t['molecule_type']:>8s} {t['atom_type']:>10s}"
                        f"  dF {t['deviation_relative']:.1e}  net {t['net_relative']:.1e}{extra}"
                    )


if __name__ == "__main__":
    main()
