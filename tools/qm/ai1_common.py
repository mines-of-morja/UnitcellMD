"""AI-1 helpers without Psi4: constants, frozen-core counting, CBS extrapolation, pass criteria.

Used by ai1_ladder.py (inside the Psi4 image) and ai1_report.py (on the host). The criteria are
the ones fixed in tools/qm/README.md, section "AI-1", before the runs.
"""

from __future__ import annotations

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


def core_pairs(z: int) -> int:
    """Doubly occupied core orbitals that frozen core freezes for element Z (H–Ar)."""
    if z <= 2:
        return 0
    if z <= 10:
        return 1
    if z <= 18:
        return 5
    raise ValueError(f"no frozen-core count for Z = {z}")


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


def level_energy(row: dict, level: str) -> float | None:
    """The total interaction energy (kcal/mol) of `level` in one result row, or None."""
    if level == "ssapt0":
        lv = row["levels"].get("sapt0")
        return None if lv is None else lv["ssapt0_e_int_kcalmol"]
    lv = row["levels"].get(level)
    return None if lv is None else lv["e_int_kcalmol"]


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


def gate2(rows: list[dict]) -> dict:
    """Per SAPT level: deviation from our cbs value per system, the EC − DMC difference, and
    whether the level passes. `chosen` is the cheapest passing level, or None."""
    ref = {r["system"]: r["levels"]["cbs"]["e_int_kcalmol"] for r in rows if "cbs" in r["levels"]}
    levels = {}
    for level in LEVEL_ORDER:
        dev, ok = {}, True
        for r in rows:
            e = level_energy(r, level)
            if r["system"] not in ref or e is None:
                ok = False if r["system"] in ref else ok
                continue
            dev[r["system"]] = round(e - ref[r["system"]], 4)
            ok &= within(e, ref[r["system"]], GATE2_ABS_KCAL, GATE2_REL)
        by_sys = {r["system"]: r for r in rows}
        diff = None
        if {"Li-EC", "Li-DMC"} <= ref.keys():
            e_ec, e_dmc = (level_energy(by_sys[s], level) for s in ("Li-EC", "Li-DMC"))
            if e_ec is None or e_dmc is None:
                ok = False
            else:
                diff = round((e_ec - e_dmc) - (ref["Li-EC"] - ref["Li-DMC"]), 4)
                ok &= abs(diff) <= GATE2_DIFF_KCAL
        levels[level] = {"deviation_kcalmol": dev, "ec_minus_dmc_deviation_kcalmol": diff,
                         "pass": ok and bool(dev)}  # fmt: skip
    chosen = next((lv for lv in LEVEL_ORDER if levels[lv]["pass"]), None)
    return {"levels": levels, "chosen": chosen}
