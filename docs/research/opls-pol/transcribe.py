"""Transcribe the OPLS&Pol parameters of Li+, PF6-, EC, EMC and DMC from the SI PDF (Wang & Wu, npj Comput. Mater. 12, 248 (2026)).

    python3 docs/research/opls-pol/transcribe.py ../Lit/Wang_2026_npj_Comput._Mater._12_248_SI.pdf

Reads Supplementary Tables 7-10 (pages 21-28) with `pdftotext -layout` and writes parameters.json next to this file, with the
SI's SHA-256. Nothing is typed by hand except which species and which rows are taken. The licence of the SI is open (README).
Run check.py afterwards: it recomputes the sums and the K_LJ of Eq. 14 from the same numbers.
"""

from __future__ import annotations

import hashlib
import json
import re
import subprocess
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
MOLECULES = {"EC": "2", "EMC": "4", "DMC": "5"}  # first digit of the atom labels in Tables 7 and 9
KEEP = ("Li+", "PF6-", "EC", "EMC", "DMC")
NUM = r"-?\d+\.\d+|-?\d+"


def page(pdf: Path, n: int) -> list[str]:
    out = subprocess.run(["pdftotext", "-layout", "-f", str(n), "-l", str(n), str(pdf), "-"], check=True, capture_output=True, text=True)
    return out.stdout.splitlines()


def atoms_table7(lines: list[str]) -> dict[str, list[dict]]:
    """Table 7: molecule atoms. Rows `label q natoms [Q]`; the molecule is the first digit of the label."""
    res: dict[str, list[dict]] = {m: [] for m in MOLECULES}
    for ln in lines:
        m = re.search(rf"\b([A-Z][A-Za-z]*)(\d)(\d)\s+({NUM})\s+(\d+)(?:\s+(\d+))?\s*$", ln)
        if not m:
            continue
        element, mol, idx, q, n = m.group(1), m.group(2), m.group(3), float(m.group(4)), int(m.group(5))
        for name, digit in MOLECULES.items():
            if mol == digit:
                res[name].append({"label": f"{element}{mol}{idx}", "q": q, "n": n})
    return res


def alphas_table9(lines: list[str]) -> tuple[dict[str, list[dict]], dict[str, dict], dict[str, float]]:
    """Table 9: atomic alpha (A^3), and per species A (A^3) and mu (Debye), mean and SD."""
    alpha: dict[str, list[dict]] = {m: [] for m in MOLECULES}
    species: dict[str, dict] = {}
    ions: dict[str, float] = {}
    for ln in lines:
        m = re.search(rf"\b([A-Z][A-Za-z]*)(\d)(\d)\s+({NUM})\s+({NUM})", ln)
        if m:
            element, mol, idx = m.group(1), m.group(2), m.group(3)
            for name, digit in MOLECULES.items():
                if mol == digit:
                    alpha[name].append({"label": f"{element}{mol}{idx}", "alpha": float(m.group(4)), "sd": float(m.group(5))})
        for name in ("EC", "EMC", "DMC", "PF6-", "Li+"):
            m2 = re.search(rf"(?:^|\s){re.escape(name)}\s+(?:[A-Za-z0-9]+\s+)?((?:{NUM})(?:\s+(?:{NUM})){{3,5}})\s*$", ln)
            if m2:
                nums = [float(x) for x in m2.group(1).split()]
                species[name] = {"A": nums[-4], "A_sd": nums[-3], "mu_debye": nums[-2], "mu_sd": nums[-1]}
        m3 = re.match(rf"\s*(P|FP)\s+({NUM})\s+({NUM})\s*$", ln)
        if m3:
            ions[m3.group(1)] = float(m3.group(2))
    return alpha, species, ions


def ion_charges(lines: list[str]) -> dict[str, dict]:
    """Table 8: P 1.34 x1 and FP -0.39 x6 of PF6-; Li q' = 1."""
    out: dict[str, dict] = {"Li+": {"Li": {"q": 1.0, "n": 1}}, "PF6-": {}}
    for ln in lines:
        m = re.match(rf"\s*(P|FP)\s+({NUM})\s+(\d+)\s*$", ln)
        if m:
            out["PF6-"][m.group(1)] = {"q": float(m.group(2)), "n": int(m.group(3))}
    return out


def pairs_table10(lines: list[str]) -> list[dict]:
    rows = []
    for ln in lines:
        m = re.match(rf"\s*(Li\+|DME|EC|FEC|EMC|DMC|PSF|TPSF|DOL|TFEO|FSI-|TFSI-|PF6-)\s+(Li\+|DME|EC|FEC|EMC|DMC|PSF|TPSF|DOL|TFEO|FSI-|TFSI-|PF6-)\s+({NUM})\s+({NUM})(?:\s+({NUM})\s+({NUM}))?\s*$", ln)
        if m and m.group(1) in KEEP and m.group(2) in KEEP:
            row = {"species_1": m.group(1), "species_2": m.group(2), "r_com_A": float(m.group(3)), "r_com_sd": float(m.group(4))}
            if m.group(5) is not None:
                row["K_LJ"] = float(m.group(5))
                row["K_LJ_sd"] = float(m.group(6))
            rows.append(row)
    return rows


def main() -> None:
    pdf = Path(sys.argv[1])
    sha = hashlib.sha256(pdf.read_bytes()).hexdigest()
    p7 = page(pdf, 21) + page(pdf, 22)
    p8 = page(pdf, 23)
    p9 = page(pdf, 24) + page(pdf, 25) + page(pdf, 26)
    p10 = page(pdf, 27) + page(pdf, 28)
    q = atoms_table7(p7)
    q_ions = ion_charges(p8)
    alpha, sp9, ion_alpha = alphas_table9(p9)
    pairs = pairs_table10(p10)
    doc = {
        "source": "C. Wang, Q. Wu, npj Comput. Mater. 12, 248 (2026), doi 10.1038/s41524-026-02118-6, Supplementary Information, Tables 7-10",
        "si_sha256": sha,
        "pages": "SI pages 21-28 (PDF page numbers)",
        "note": "q' are the charges of the polarizable model before the Drude split (q_DC = q' + q_D, q_DP = -q_D). Ion charges are the full +-1: this model does not scale ions. H alphas are listed but are lumped into the bonded heavy atom in the model (SI Note 2). K_LJ of the Li+ pairs is the single merged cell '1 /' of Table 10, read as 1 for all Li+ pairs.",
        "molecules": {name: {"atoms": [{**a, **{k: v for k, v in next((x for x in alpha[name] if x["label"] == a["label"]), {}).items() if k in ("alpha", "sd")}} for a in q[name]], **sp9.get(name, {}), "Q": 0} for name in MOLECULES},
        "ions": {
            "Li+": {"Q": 1, "atoms": [{"label": "Li", **q_ions["Li+"]["Li"], "alpha": None}], **sp9.get("Li+", {})},
            "PF6-": {"Q": -1, "atoms": [{"label": k, **v, "alpha": ion_alpha.get(k)} for k, v in q_ions["PF6-"].items()], **sp9.get("PF6-", {})},
        },
        "pairs": pairs,
    }
    (HERE / "parameters.json").write_text(json.dumps(doc, indent=1, ensure_ascii=False) + "\n")
    print("wrote", HERE / "parameters.json", "| pairs:", len(pairs), "| atoms:", {k: len(v["atoms"]) for k, v in doc["molecules"].items()})


if __name__ == "__main__":
    main()
