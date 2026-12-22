"""Read the output of precision_terms.py against the readings fixed before the run (README §4; issue #73).

    python3 summarize.py OUT/gpu/precision_terms.json [--cpu OUT/cpu/precision_terms.json] [--out DIR]

The input is the GPU job's JSON (platforms Reference, HIP:mixed, HIP:double, with timing). The CPU job's JSON, if
given, adds its platform as a column for comparison. Writes DIR/summary.json and DIR/summary.md (DIR is the input's
folder by default) and prints the Markdown, so that the queue log holds it too.

Standard library only. It decides nothing: it applies README §4 as written. Readings 1, 3 and 4 carry numbers fixed
there (80 %, 10^5, 2e-4, 0.1 k_BT, 2x). Reading 2 carries none, so its share is shown and not judged. Each reading is
evaluated on both configurations (`reference` and `relaxed`) and is met only if it is met on both. Each number below
cites its source. Exit 0 when the summary is written, whatever the readings say. Exit 2 for a missing or malformed
input.
"""

from __future__ import annotations

import argparse
import json
import math
import sys
from pathlib import Path

PME_SHARE_MIN = 0.80  # README §4.1: >= 80 % of |dE| in the two NonbondedForce groups
MAGNITUDE_RATIO_MIN = 1e5  # README §4.1: core-Drude reciprocal magnitude >= 1e5 x |dE|
MIXED_FORCE_TOL = 2e-4  # ADR 0012 §2 (mixed); README §4.3: per force group
DU_LIMIT_KT = 0.1  # README §4.3: |dU error| of every volume move
SPEED_RATIO_MAX = 2.0  # README §4.4: double within 2x of mixed
ENERGY_TOL = 1e-6  # ADR 0010, ADR 0012 §2: conformance energy, every precision
# ADR 0012 §2; "single": the CPU platform, which computes pair forces in single precision
FORCE_TOL = {"double": 1e-5, "mixed": 2e-4, "single": 2e-4}
EARLIER = {  # conformance of the same box in the chain runs (studies/2026-12-12_pol-chain-smoke/README.md), bridge b3ad7b4
    "HIP:mixed": "1.9e-06 / 1.7e-05 (job 6d27)",
    "HIP:double": "1.9e-07 / 9.7e-08 (job 977e)",
}
CONFIGS = ("reference", "relaxed")


class InputError(Exception):
    pass


def load(path: Path) -> dict:
    try:
        data = json.loads(path.read_text())
    except (OSError, ValueError) as exc:
        raise InputError(f"cannot read {path}: {exc}") from exc
    for key in ("groups", "configs", "magnitudes", "barostat_moves"):
        if key not in data:
            raise InputError(f"{path}: no '{key}'; not an output of precision_terms.py")
    for c in CONFIGS:
        if "Reference" not in data["configs"].get(c, {}):
            raise InputError(f"{path}: configuration '{c}' without the Reference platform")
    return data


def platforms(data: dict) -> list[str]:
    return [p for p in data["configs"]["reference"] if p != "Reference"]


def precision(platform: str) -> str:
    name, _, prec = platform.partition(":")
    return prec or ("single" if name == "CPU" else "double")


def group_kind(label: str) -> str:
    if label.startswith("NonbondedForce:"):
        return "pme"
    if "Thole/TT" in label:
        return "thole"
    return "other"


def _ratio(a: float, b: float) -> float | None:
    return a / b if b else None


def localisation(data: dict, platform: str, config: str) -> dict:
    """Readings 1 and 2 on one configuration: where the energy deviation from Reference sits."""
    row = data["configs"][config][platform]
    labels = data["groups"]
    de_total = row["minus_reference_kjmol"]
    de = {k: g["minus_reference_kjmol"] for k, g in row["groups"].items()}
    by_kind = {"pme": 0.0, "thole": 0.0, "other": 0.0}
    for k, v in de.items():
        by_kind[group_kind(labels[k])] += v
    abs_sum = sum(abs(v) for v in de.values())
    largest = max(de, key=lambda k: abs(de[k]))
    mag = data["magnitudes"].get(config, {}).get("core_drude_reciprocal_kjmol")
    e_config = data["configs"][config]["Reference"]["energy_kjmol"]
    share_pme = _ratio(by_kind["pme"], de_total)
    magnitude_ratio = abs(mag) / abs(de_total) if mag is not None and de_total else None
    return {
        "delta_e_kjmol": de_total,
        "delta_e_relative_to_configuration": _ratio(abs(de_total), abs(e_config)),
        "share_pme": share_pme,
        "share_pme_of_abs_sum": _ratio(sum(abs(v) for k, v in de.items() if group_kind(labels[k]) == "pme"), abs_sum),
        "share_thole": _ratio(by_kind["thole"], de_total),
        "largest_group": {
            "label": labels[largest],
            "delta_e_kjmol": de[largest],
            "share": _ratio(de[largest], de_total),
        },
        "core_drude_reciprocal_over_delta_e": magnitude_ratio,
        "reading_1_met": bool(
            share_pme is not None
            and share_pme >= PME_SHARE_MIN
            and magnitude_ratio is not None
            and magnitude_ratio >= MAGNITUDE_RATIO_MIN
        ),
    }


def forces(data: dict, platform: str, config: str) -> dict:
    """Reading 3, forces: the largest force deviation from Reference per group, relative to the largest force."""
    row = data["configs"][config][platform]
    labels = data["groups"]
    worst = max(row["groups"], key=lambda k: row["groups"][k]["force_minus_reference_relative"])
    group_max = row["groups"][worst]["force_minus_reference_relative"]
    return {
        "total_relative": row["force_minus_reference_relative"],
        "largest_group_relative": group_max,
        "largest_group": labels[worst],
        "met": group_max < MIXED_FORCE_TOL,
    }


def barostat(data: dict, platform: str) -> dict:
    """Reading 3, volume moves: the error of dU against Reference, in k_B T."""
    errors = {dv: row[platform]["error_kT"] for dv, row in data["barostat_moves"].items() if platform in row}
    if not errors:
        return {"errors_kT": {}, "max_abs_kT": None, "met": False}
    worst = max(abs(v) for v in errors.values())
    return {"errors_kT": errors, "max_abs_kT": worst, "met": worst < DU_LIMIT_KT}


def conformance(data: dict, platform: str) -> dict:
    row = data["configs"]["reference"][platform]
    e, f = row.get("conformance_energy_relative"), row.get("conformance_force_relative")
    ftol = FORCE_TOL[precision(platform)]
    return {
        "energy_relative": e,
        "energy_limit": ENERGY_TOL,
        "energy_passes": e is not None and e <= ENERGY_TOL,
        "force_relative": f,
        "force_limit": ftol,
        "force_passes": f is not None and f <= ftol,
        "earlier": EARLIER.get(platform),
    }


def speed(data: dict) -> dict:
    t = data.get("timing", {})
    mixed, double = t.get("HIP:mixed"), t.get("HIP:double")
    if not (mixed and double):
        return {"measured": False, "met": None}
    ratio = mixed["ns_per_day"] / double["ns_per_day"]
    finite = bool(mixed["finite"] and double["finite"])
    return {
        "measured": True,
        "mixed_ns_per_day": mixed["ns_per_day"],
        "double_ns_per_day": double["ns_per_day"],
        "mixed_over_double": ratio,
        "finite": finite,
        "met": finite and ratio <= SPEED_RATIO_MAX,
    }


def summarize(gpu: dict, cpu: dict | None = None) -> dict:
    sources = [(gpu, p) for p in platforms(gpu)] + ([(cpu, p) for p in platforms(cpu)] if cpu else [])
    out = {
        "openmm": {"gpu_json": gpu.get("openmm"), "cpu_json": cpu.get("openmm") if cpu else None},
        "platforms": {},
        "speed": speed(gpu),
    }
    for data, p in sources:
        loc = {c: localisation(data, p, c) for c in CONFIGS}
        frc = {c: forces(data, p, c) for c in CONFIGS}
        bar = barostat(data, p)
        out["platforms"][p] = {
            "conformance": conformance(data, p),
            "localisation": loc,
            "forces": frc,
            "barostat": bar,
            "reading_1_located_in_pme": all(loc[c]["reading_1_met"] for c in CONFIGS),
            "reading_3_dynamics": all(frc[c]["met"] for c in CONFIGS) and bar["met"],
        }
    return out


def _e(x: float | None, fmt: str = ".1e") -> str:
    if x is None or (isinstance(x, float) and math.isnan(x)):
        return "–"
    return format(x, fmt)


def _pct(x: float | None) -> str:
    return "–" if x is None else f"{100 * x:.0f} %"


def _yes(b: bool | None) -> str:
    return {True: "**met**", False: "**not met**", None: "not measured"}[b]


def markdown(gpu: dict, cpu: dict | None, s: dict) -> str:
    plats = list(s["platforms"])
    lines = [
        "# #73 precision diagnosis: summary of `precision_terms.py` against README §4",
        "",
        f"OpenMM {s['openmm']['gpu_json']} (input)"
        + (f", {s['openmm']['cpu_json']} (--cpu input)" if cpu else "")
        + ". Readings, not acceptance criteria: the 10⁻⁶ limit is not touched (README §4).",
        "",
        "## Conformance against the Rust engine (configuration `reference`)",
        "",
        "| platform | energy, relative | limit | force, relative | limit | earlier, same box |",
        "|---|---|---|---|---|---|",
    ]
    for p in plats:
        c = s["platforms"][p]["conformance"]
        lines.append(
            f"| {p} | {_e(c['energy_relative'])} | {c['energy_limit']:.0e} | {_e(c['force_relative'])} |"
            f" {c['force_limit']:.0e} | {c['earlier'] or '–'} |"
        )
    lines += ["", "## Readings (README §4)", ""]
    lines += ["| reading | " + " | ".join(plats) + " |", "|---|" + "---|" * len(plats)]

    def row(name: str, fn) -> None:
        lines.append(f"| {name} | " + " | ".join(fn(s["platforms"][p]) for p in plats) + " |")

    for c in CONFIGS:
        row(f"ΔE ({c}), kJ/mol", lambda v, c=c: _e(v["localisation"][c]["delta_e_kjmol"], "+.4f"))
        row(f"ΔE / E ({c})", lambda v, c=c: _e(v["localisation"][c]["delta_e_relative_to_configuration"]))
    for c in CONFIGS:
        row(f"1. share of ΔE in PME ({c}); of Σ\\|ΔE\\|", lambda v, c=c: (
            f"{_pct(v['localisation'][c]['share_pme'])}; {_pct(v['localisation'][c]['share_pme_of_abs_sum'])}"
        ))  # fmt: skip
        row(f"1. core–Drude reciprocal / \\|ΔE\\| ({c})",
            lambda v, c=c: _e(v["localisation"][c]["core_drude_reciprocal_over_delta_e"]))  # fmt: skip
    row("**1. located in PME** (≥ 80 % and ≥ 10⁵, both configurations)", lambda v: _yes(v["reading_1_located_in_pme"]))
    for c in CONFIGS:
        row(f"2. share of ΔE in Thole/TT ({c})", lambda v, c=c: _pct(v["localisation"][c]["share_thole"]))
        row(f"2. largest group ({c})", lambda v, c=c: (
            f"{v['localisation'][c]['largest_group']['label']} ({_pct(v['localisation'][c]['largest_group']['share'])})"
        ))  # fmt: skip
    for c in CONFIGS:
        row(f"3. largest force deviation of a group ({c})", lambda v, c=c: (
            f"{_e(v['forces'][c]['largest_group_relative'])} ({v['forces'][c]['largest_group']})"
        ))  # fmt: skip
        row(f"3. force deviation, all terms ({c})", lambda v, c=c: _e(v["forces"][c]["total_relative"]))
    row("3. largest \\|ΔU error\\| of a volume move, k_BT", lambda v: _e(v["barostat"]["max_abs_kT"], ".3f"))
    row("**3. dynamics** (groups < 2·10⁻⁴ on both configurations, every \\|ΔU error\\| < 0.1 k_BT)",
        lambda v: _yes(v["reading_3_dynamics"]))  # fmt: skip
    sp = s["speed"]
    lines += ["", "## Speed (reading 4)", ""]
    if sp["measured"]:
        lines.append(
            f"HIP mixed {sp['mixed_ns_per_day']:.1f} ns/day, HIP double {sp['double_ns_per_day']:.1f} ns/day,"
            f" ratio {sp['mixed_over_double']:.2f} (finite: {sp['finite']}). **4. double within 2× of mixed:**"
            f" {_yes(sp['met'])}."
        )
    else:
        lines.append("Not measured (no timing for both HIP:mixed and HIP:double in the input).")
    lines += ["", "## Per force group: ΔE against Reference (kJ/mol) and relative force deviation", ""]
    for c in CONFIGS:
        lines += [f"Configuration `{c}`:", "", "| group | E_Reference | " + " | ".join(plats) + " |"]
        lines.append("|---|---|" + "---|" * len(plats))
        for k, label in gpu["groups"].items():
            e_ref = gpu["configs"][c]["Reference"]["groups"][k]["energy_kjmol"]
            cells = []
            for p in plats:
                data = gpu if p in gpu["configs"][c] else cpu
                g = data["configs"][c][p]["groups"].get(k) if data else None
                cells.append(
                    "–"
                    if g is None
                    else f"{g['minus_reference_kjmol']:+.4f}; {_e(g['force_minus_reference_relative'])}"
                )
            lines.append(f"| {label} | {e_ref:+.3f} | " + " | ".join(cells) + " |")
        lines.append("")
    lines += [
        "## What README §4 says follows",
        "",
        (
            "- **1 met:** OpenMM's single-precision handling of the large Drude charges, not our kernels. Either (a)"
            " double stays, or a remedy is designed: a stable form of the core–own-Drude exclusion correction in the"
            " bridge, or (b′) of polarizability.md §8 (energy check in a double context, run in mixed), which needs an"
            " ADR amending ADR 0012 §2."
        ),
        "- **2 (the Thole/TT groups carry the deviation):** a formulation fix in `drude.py` (ucmd-engine), test-first.",
        (
            "- **3 met:** mixed is plausible for NVT and NPT; ADR 0012 §3's statistical comparison on a Drude box is"
            " the admission test. **3 not met:** mixed is not pursued."
        ),
        (
            "- **4 met:** (a) costs less than #73 assumes; the campaign numbers of"
            " `docs/research/gruber/plan_numbers.py` are recomputed with the measured ratio."
        ),
        "",
    ]
    return "\n".join(lines)


def _clean(x):
    """JSON without NaN or infinities."""
    if isinstance(x, float) and not math.isfinite(x):
        return None
    if isinstance(x, dict):
        return {k: _clean(v) for k, v in x.items()}
    if isinstance(x, list):
        return [_clean(v) for v in x]
    return x


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("gpu_json", type=Path)
    ap.add_argument("--cpu", type=Path, help="the CPU job's precision_terms.json, for comparison")
    ap.add_argument("--out", type=Path, help="output folder (default: the folder of GPU_JSON)")
    args = ap.parse_args(argv)
    try:
        gpu = load(args.gpu_json)
        cpu = load(args.cpu) if args.cpu else None
        s = summarize(gpu, cpu)
    except (InputError, KeyError, TypeError, ValueError) as exc:
        print(f"summarize: {exc!r}", file=sys.stderr)
        return 2
    out = args.out or args.gpu_json.parent
    out.mkdir(parents=True, exist_ok=True)
    text = markdown(gpu, cpu, s)
    (out / "summary.json").write_text(json.dumps(_clean(s), indent=1, allow_nan=False) + "\n")
    (out / "summary.md").write_text(text)
    print(text)
    return 0


if __name__ == "__main__":
    sys.exit(main())
