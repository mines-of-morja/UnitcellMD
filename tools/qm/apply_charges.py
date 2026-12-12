"""Apply RESP charges to a builder molecule TOML, text-level, everything else untouched.

Takes the charge JSON written by resp.py (format 'ucmd-resp-charges' v1) and a builder
molecule TOML (ucmd-builder forcefields/*.toml, one atom entry per line) and returns the
TOML text with the atom `charge` values replaced by the RESP charges. The atom names and
their order must match the JSON exactly and the total charge must hold to 1e-6, else the
application is refused. Bonds, angles, dihedrals, LJ tables, units, citations, comments and
formatting stay byte-for-byte identical — no TOML writer is involved (tomllib reads, the
substitution is a regex on the charge token of each atom line). The builder repo is not
modified; write the result to a new file (e.g. EC_qm.toml).

    python apply_charges.py --toml EC.toml --resp EC_resp.json --out EC_qm.toml
"""

from __future__ import annotations

import argparse
import json
import re
import tomllib
from pathlib import Path

FORMAT = "ucmd-resp-charges"
FORMAT_VERSION = 1
TOTAL_CHARGE_TOL = 1e-6

_ATOMS_OPEN = re.compile(r"^\s*atoms\s*=\s*\[")
_ATOMS_CLOSE = re.compile(r"^\s*\]")
_NAME = re.compile(r'\bname\s*=\s*"([^"]+)"')
_CHARGE = re.compile(r"(charge\s*=\s*)[-+]?[0-9][0-9.eE+-]*")


def _format_charge(q: float) -> str:
    """Shortest TOML float at the JSON's 8-decimal precision (0.578745, -0.39258, 0.0)."""
    s = f"{q:.8f}".rstrip("0")
    return s + "0" if s.endswith(".") else s


def apply_charges(toml_text: str, resp_json: dict | str) -> str:
    """TOML text with the atom charges replaced by the RESP charges of resp_json.

    resp_json is the parsed 'ucmd-resp-charges' v1 dict (or its JSON string). Refuses
    (ValueError, nothing written) when the format differs, the JSON carries no atom names,
    the names/order differ from the TOML's atoms array, the molecule name differs, or the
    total charge moves by more than 1e-6.
    """
    doc = json.loads(resp_json) if isinstance(resp_json, str) else dict(resp_json)
    if doc.get("format") != FORMAT or doc.get("format_version") != FORMAT_VERSION:
        raise ValueError(
            f"expected a {FORMAT!r} v{FORMAT_VERSION} charge JSON (resp.py), got format "
            f"{doc.get('format')!r} version {doc.get('format_version')!r}"
        )
    data = tomllib.loads(toml_text)
    atoms = data["atoms"]
    names = [str(a["name"]) for a in atoms]
    old_q = [float(a["charge"]) for a in atoms]
    resp_names = doc.get("atom_names")
    if resp_names is None:
        raise ValueError(
            "the charge JSON has no atom_names (resp.py was run without --toml): the "
            "charges cannot be placed on named atoms"
        )
    if [str(n) for n in resp_names] != names:
        raise ValueError(
            f"atom names/order differ (no silent reordering): JSON {list(resp_names)}, "
            f"TOML {names}"
        )
    if "molecule" in doc and "name" in data and str(doc["molecule"]) != str(data["name"]):
        raise ValueError(
            f"molecule mismatch: JSON is for {doc['molecule']!r}, TOML is {data['name']!r}"
        )
    new_q = [float(q) for q in doc["charges"]]
    if len(new_q) != len(names):
        raise ValueError(f"{len(new_q)} charges for {len(names)} atoms")
    if abs(sum(new_q) - sum(old_q)) > TOTAL_CHARGE_TOL:
        raise ValueError(
            f"total charge moves {sum(old_q):.8f} -> {sum(new_q):.8f}, more than "
            f"{TOTAL_CHARGE_TOL:g}"
        )
    lines = toml_text.splitlines(keepends=True)
    out: list[str] = []
    in_atoms = False
    i_atom = 0
    for line in lines:
        if not in_atoms and _ATOMS_OPEN.match(line):
            in_atoms = True
            out.append(line)
            continue
        if in_atoms and _ATOMS_CLOSE.match(line):
            in_atoms = False
            out.append(line)
            continue
        if in_atoms and (m := _NAME.search(line)):
            if i_atom >= len(names) or m.group(1) != names[i_atom]:
                raise ValueError(
                    f"atom entry {i_atom} of the TOML text is {m.group(1)!r}, the atoms "
                    f"array expects {names[i_atom] if i_atom < len(names) else '<none>'!r}"
                )
            new_line, n_sub = _CHARGE.subn(
                lambda mo, i=i_atom: mo.group(1) + _format_charge(new_q[i]), line, count=1
            )
            if n_sub != 1:
                raise ValueError(f"atom {m.group(1)!r}: no 'charge = <number>' on its line")
            out.append(new_line)
            i_atom += 1
            continue
        out.append(line)
    if i_atom != len(names):
        raise ValueError(f"found {i_atom} atom entries in the text, expected {len(names)}")
    return "".join(out)


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("--toml", type=Path, required=True, help="builder molecule TOML (input)")
    ap.add_argument("--resp", type=Path, required=True, help="charge JSON from resp.py")
    ap.add_argument("--out", type=Path, required=True, help="output TOML, e.g. EC_qm.toml")
    args = ap.parse_args()
    with open(args.toml, encoding="utf-8", newline="") as fh:  # newline="": no \n -> \r\n
        text = fh.read()
    doc = json.loads(args.resp.read_text(encoding="utf-8"))
    out = apply_charges(text, doc)
    with open(args.out, "w", encoding="utf-8", newline="") as fh:
        fh.write(out)
    data = tomllib.loads(out)
    total = sum(float(a["charge"]) for a in data["atoms"])
    print(
        f"{args.out}: {len(data['atoms'])} atoms of {data.get('name')!r}, "
        f"total charge {total:.8f}; only the charge values changed"
    )


if __name__ == "__main__":
    main()
