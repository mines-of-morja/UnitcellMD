"""AI-1 helpers without Psi4: constants, frozen-core counting, CBS extrapolation, pass criteria.

Used by ai1_ladder.py (inside the Psi4 image) and ai1_report.py (on the host). The criteria are
the ones fixed in tools/qm/README.md, section "AI-1", before the runs.
"""

from __future__ import annotations

import math

# CODATA 2018 (spec/units.md): hartree energy 4.3597447222071e-18 J, N_A 6.02214076e23 /mol
KJMOL_PER_HARTREE = 4.3597447222071e-18 * 6.02214076e23 / 1e3
KCAL_IN_KJ = 4.184  # thermochemical calorie (exact)

# Gate 1: our cbs protocol reproduces the published S66 value (kcal/mol, or relative)
GATE1_ABS_KCAL = 0.10
GATE1_REL = 0.01
# Gate 2: a SAPT level agrees with our cbs reference (per system; and on the EC − DMC difference)
GATE2_ABS_KCAL = 0.5
GATE2_REL = 0.02
GATE2_DIFF_KCAL = 0.5
# cheapest first; sSAPT0 comes from the sapt0 run
LEVEL_ORDER = ["sapt0", "ssapt0", "sapt2+", "sapt2+(3)dmp2"]
# AI-1b (tools/qm/README.md, "AI-1b"): SAPT(DFT) runs; "-disp" is the same run with the
# exchange-dispersion scaled by Disp20/Disp20,u (no fitted number) instead of Psi4's fixed 0.770
AI1B_RUNS = ["saptdft-adz", "saptdft-atz"]
AI1B_LEVELS = [v for run in AI1B_RUNS for v in (run + "-disp", run)]


def li_dimer_geometry(complex_xyz: str, partner_charge: int = 0) -> str:
    """Psi4 two-fragment geometry (Li⁺ | partner) from a li_binding_qm.py complex. The partner is
    a neutral solvent (charge 0) or an anion (POL-R1: PF₆⁻, charge −1).

    `complex_xyz` is Psi4's save_string_xyz form: a "charge multiplicity" line, then one atom per
    line, Li first. Psi4 writes the element in capitals ("LI"), so the symbol is compared without
    case. The coordinates are copied as written (Å).
    """
    atoms = [ln.split() for ln in complex_xyz.splitlines()[1:] if ln.strip()]
    if not atoms or atoms[0][0].capitalize() != "Li":
        raise ValueError("the first atom of the complex must be Li")
    if any(a[0].capitalize() == "Li" for a in atoms[1:]):
        raise ValueError("more than one Li in the complex")
    line = "{:2s} {:>16s} {:>16s} {:>16s}".format
    return "\n".join(
        ["1 1", line("Li", *atoms[0][1:]), "--", f"{partner_charge} 1",
         *[line(a[0].capitalize(), *a[1:]) for a in atoms[1:]],
         "units angstrom", "symmetry c1", "no_reorient", "no_com"]
    )  # fmt: skip


def core_pairs(z: int) -> int:
    """Doubly occupied core orbitals that frozen core freezes for element Z (H–Ar)."""
    if z <= 2:
        return 0
    if z <= 10:
        return 1
    if z <= 18:
        return 5
    raise ValueError(f"no frozen-core count for Z = {z}")


# an orbital below this (hartree) is a core orbital of a second-row atom (C 1s ≈ −11, O 1s ≈ −21);
# the Li⁺ 1s lies near −2.8 and valence orbitals above −2
CORE_EPS = -5.0


def frozen_cores_except_li(zs: list[int]) -> int:
    """Frozen orbitals of the core-consistent reference cbs-cv (README "AI-1c"): the cores of all
    atoms except Li, whose 1s is correlated (it is active in Psi4's SAPT of bare Li⁺)."""
    return sum(core_pairs(z) for z in zs if z != 3)


def active_electrons(zs: list[int], charge: int) -> int:
    """Electrons left to correlate under frozen core, for the real (non-ghost) atoms `zs`."""
    n = sum(zs) - charge - 2 * sum(core_pairs(z) for z in zs)
    if n < 0:
        raise ValueError(f"negative active electron count for Z = {zs}, charge {charge}")
    return n


def helgaker_corl(e_small: float, e_large: float, x_small: int, x_large: int) -> float:
    """Two-point X⁻³ extrapolation of a correlation energy (Helgaker's formula, as used by S66)."""
    if x_large <= x_small:
        raise ValueError("x_large must exceed x_small")
    a, b = x_large**3, x_small**3
    return (a * e_large - b * e_small) / (a - b)


def within(value: float, reference: float, abs_tol: float, rel_tol: float) -> bool:
    return abs(value - reference) <= max(abs_tol, rel_tol * abs(reference))


# Issue #118 (README "AI-1b", "Plausibility check"): Disp20/Disp20,u, the coupled over the
# uncoupled FDDS dispersion of a SAPT(DFT) run, must lie in this range (both ends included).
# Chosen 2026-12-22 under the author's delegation of 2026-12-21, from the stored runs: the valid
# ones (S66 1, 4, 20, 44 at aug-cc-pVDZ and aug-cc-pVTZ) lie at 0.686–0.781, the bare-Li⁺ runs
# whose coupled dispersion collapsed at 0.0055–0.056. The range lets coupling remove 0–50 % of the
# uncoupled dispersion, about 20 points beyond the 22–31 % of the valid runs on either side.
DISP_RATIO_RANGE = (0.5, 1.0)


def disp_ratio_check(disp20: float, disp20_u: float,
                     bounds: tuple[float, float] = DISP_RATIO_RANGE) -> dict:  # fmt: skip
    """Disp20/Disp20,u of one SAPT(DFT) run (any energy unit, the same for both) against
    `bounds`. A zero or non-finite ratio fails; `reason` is None if the run passes."""
    lo, hi = bounds
    ratio = disp20 / disp20_u if disp20_u else math.nan
    ok = lo <= ratio <= hi  # False for NaN
    finite = math.isfinite(ratio)
    return {
        "disp20_over_disp20u": round(ratio, 4) if finite else None,
        "range": [lo, hi],
        "pass": ok,
        "reason": None if ok else (
            f"Disp20/Disp20,u = {ratio:.4f} outside [{lo}, {hi}]: the coupled dispersion is "
            "implausible (tools/qm/README.md, AI-1b, Plausibility check; issue #118)"
        ),
    }  # fmt: skip


def flag_implausible_saptdft(lv: dict, disp20: float, disp20_u: float) -> str | None:
    """Store the Disp20/Disp20,u check in a SAPT(DFT) result `lv`; if it fails, mark the result
    with `invalid` (the reason) and return the reason. The energies stay in the result."""
    check = disp_ratio_check(disp20, disp20_u)
    lv["disp_ratio_check"] = {k: v for k, v in check.items() if k != "reason"}
    if check["pass"]:
        return None
    lv["invalid"] = check["reason"]
    return check["reason"]


def run_of(level: str) -> str:
    """The ai1_ladder.py run that yields `level` (sSAPT0 and the "-disp" variants are derived)."""
    if level == "ssapt0":
        return "sapt0"
    return level.removesuffix("-disp")


def level_energy(row: dict, level: str) -> float | None:
    """The total interaction energy (kcal/mol) of `level` in one result row, or None. A result
    marked `invalid` (issue #118) counts as missing: its values stay in the file, unused."""
    lv = row["levels"].get(run_of(level))
    if lv is None or lv.get("invalid"):
        return None
    if level == "ssapt0":
        return lv["ssapt0_e_int_kcalmol"]
    if level.endswith("-disp"):
        return lv["disp_scheme_e_int_kcalmol"]
    return lv["e_int_kcalmol"]


def level_wall(row: dict, level: str) -> float | None:
    """Measured wall time (s) of the run behind `level` in one row (cbs: the sum of its parts)."""
    lv = row["levels"].get(run_of(level))
    if lv is None:
        return None
    w = lv["wall_s"]
    return sum(w.values()) if isinstance(w, dict) else w


def grac_shift(ip_hartree: float, homo_hartree: float) -> float:
    """GRAC shift (hartree) for SAPT(DFT): the vertical IP plus the HOMO energy of the
    uncorrected functional, i.e. how far −ε_HOMO lies below the IP. Psi4 needs it per monomer."""
    if homo_hartree >= 0 or ip_hartree <= 0:
        raise ValueError(f"unphysical IP {ip_hartree} or HOMO {homo_hartree} (hartree)")
    shift = ip_hartree + homo_hartree
    if shift <= 0:
        raise ValueError(f"GRAC shift {shift} ≤ 0: −HOMO lies above the IP")
    return shift


# AI-1b amendment 2026-12-08 (README): a focal-point IP may replace DF-CCSD(T)/aug-cc-pVTZ if it
# matches every IP already computed that way within this bound. The README's measured sensitivity:
# 0.004 hartree (0.1 eV) moves E_int by about 0.02 kcal/mol, against gate bands of 0.5 kcal/mol or 2 %.
IP_CHECK_TOL_HARTREE = 0.004


def focal_point(cc_small: float, mp2_small: float, mp2_large: float) -> float:
    """Total energy (hartree) estimated as E_CCSD(T)(small basis) + [E_MP2(large) − E_MP2(small)]:
    the coupled-cluster correction from the small basis, the basis-set increment from MP2."""
    return cc_small + (mp2_large - mp2_small)


def ip_check(pairs: list[dict], tol: float = IP_CHECK_TOL_HARTREE) -> dict:
    """Compare focal-point IPs with directly computed ones. `pairs`: dicts with `name`, `fp` and
    `ref` (hartree). Passes if every |fp − ref| ≤ tol; with no pair there is nothing to pass."""
    rows = [{**p, "diff_hartree": p["fp"] - p["ref"]} for p in pairs]
    worst = max((abs(r["diff_hartree"]) for r in rows), default=None)
    return {
        "tolerance_hartree": tol,
        "rows": rows,
        "max_abs_diff_hartree": worst,
        "pass": bool(rows) and worst <= tol,
    }


def ip_all_electron(zs: list[int], charge: int) -> bool:
    """True if a vertical IP of this monomer must be computed without frozen core: the cation
    would have no active electron left (bare Li⁺ → Li²⁺)."""
    n_cation = sum(zs) - (charge + 1) - 2 * sum(core_pairs(z) for z in zs)
    return n_cation < 1


def gate1(rows: list[dict]) -> list[dict]:
    """Our cbs value against the published S66 value, per S66 row."""
    out = []
    for r in rows:
        if "reference_kcalmol" not in r or "cbs" not in r["levels"]:
            continue
        ours, ref = r["levels"]["cbs"]["e_int_kcalmol"], r["reference_kcalmol"]
        out.append({"system": r["system"], "name": r["name"], "cbs": ours, "s66": ref,
                    "diff": round(ours - ref, 4),
                    "pass": within(ours, ref, GATE1_ABS_KCAL, GATE1_REL)})  # fmt: skip
    return out


def has_li(row: dict) -> bool:
    """True if the system contains a Li atom (from its stored Psi4 geometry)."""
    return any(ln.split()[:1] == ["Li"] for ln in row.get("geometry", "").splitlines())


def reference(row: dict, scheme: str = "cbs") -> float | None:
    """Gate 2's reference energy (kcal/mol), or None if it is missing.

    "cbs": the frozen-core S66 composite, as AI-1 was run and recorded.
    "cv" (AI-1c, README): in systems with Li, the core-consistent cbs-cv instead, whose Li 1s is
    correlated as in Psi4's SAPT of bare Li⁺; other systems keep cbs."""
    level = "cbs-cv" if scheme == "cv" and has_li(row) else "cbs"
    lv = row["levels"].get(level)
    return None if lv is None else lv["e_int_kcalmol"]


def gate2(rows: list[dict], order: list[str] = LEVEL_ORDER, scheme: str = "cbs") -> dict:
    """Per SAPT level: deviation from the reference per system, the EC − DMC difference, and
    whether the level passes. The judged systems are those with a cbs result; a missing
    reference (scheme "cv" before cbs-cv exists) fails every level (`complete` False).
    `chosen` is the first passing level of `order`, or None."""
    judged = [r for r in rows if "cbs" in r["levels"]]
    ref_all = {r["system"]: reference(r, scheme) for r in judged}
    complete = all(v is not None for v in ref_all.values())
    ref = {k: v for k, v in ref_all.items() if v is not None}
    by_sys = {r["system"]: r for r in rows}
    levels = {}
    for level in order:
        dev, ok = {}, complete
        for system, e_ref in ref.items():
            e = level_energy(by_sys[system], level)
            if e is None:
                ok = False
                continue
            dev[system] = round(e - e_ref, 4)
            ok &= within(e, e_ref, GATE2_ABS_KCAL, GATE2_REL)
        diff = None
        if {"Li-EC", "Li-DMC"} <= ref.keys():
            e_ec, e_dmc = (level_energy(by_sys[s], level) for s in ("Li-EC", "Li-DMC"))
            if e_ec is None or e_dmc is None:
                ok = False
            else:
                diff = round((e_ec - e_dmc) - (ref["Li-EC"] - ref["Li-DMC"]), 4)
                ok &= abs(diff) <= GATE2_DIFF_KCAL
        walls = [level_wall(r, level) for r in judged]
        levels[level] = {
            "deviation_kcalmol": dev,
            "ec_minus_dmc_deviation_kcalmol": diff,
            "pass": ok and bool(dev),
            "wall_s_total": None if not walls or None in walls else round(sum(walls), 1),  # type: ignore[arg-type]
        }
    chosen = next((lv for lv in order if levels[lv]["pass"]), None)
    return {"levels": levels, "chosen": chosen, "complete": complete, "scheme": scheme}


def gate2b(rows: list[dict], scheme: str = "cbs") -> dict:
    """AI-1b: the SAPT(DFT) variants under gate 2's bands. The cheapest passing variant by
    measured wall time (the "-disp" variant first at equal time: it has no fitted number)
    replaces AI-1's level if its total wall time over the same systems is lower, or if AI-1
    chose none. Once any SAPT(DFT) run exists, nothing is chosen (`chosen` None) until both
    runs exist for every judged system (`ai1b_complete`): the rule compares complete sets."""
    ai1 = gate2(rows, scheme=scheme)
    b = gate2(rows, AI1B_LEVELS, scheme=scheme)
    judged = [r for r in rows if "cbs" in r["levels"]]
    started = any(run in r["levels"] for r in rows for run in AI1B_RUNS)
    ran = all(run in r["levels"] for r in judged for run in AI1B_RUNS)
    passing = [lv for lv in AI1B_LEVELS if b["levels"][lv]["pass"]]
    best = min(passing, key=lambda lv: (b["levels"][lv]["wall_s_total"], AI1B_LEVELS.index(lv)),
               default=None)  # fmt: skip
    chosen = ai1["chosen"]
    if best is not None:
        t_best = b["levels"][best]["wall_s_total"]
        t_ai1 = None if chosen is None else ai1["levels"][chosen]["wall_s_total"]
        if t_ai1 is None or t_best < t_ai1:
            chosen = best
    if started and not ran:
        chosen = None
    return {"levels": b["levels"], "ai1_levels": ai1["levels"], "best": best,
            "ai1_chosen": ai1["chosen"], "chosen": chosen, "complete": b["complete"],
            "ai1b_started": started, "ai1b_complete": ran}  # fmt: skip
