"""apply_charges.py: RESP charges into a builder molecule TOML, text-level (no Psi4).

python -m pytest tools/qm/test_apply_charges.py
"""

import json
import sys
import tomllib
from pathlib import Path

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parent))
import apply_charges as ac

# miniature in the format of ucmd-builder .../opls-aa-carbonates/EC.toml: one atom entry
# per line, charge as a plain float, other tables and comments around (xyz left out to
# keep the lines short; apply_charges only needs name and charge)
EC_LIKE_TOML = """# comment that must survive byte-for-byte
name = "toymol"
description = "toy EC-like molecule"
formal_charge = 0
atoms = [
  { name = "C00", element = "C", type = "opls_800", charge = 0.578745, mass = 12.011 },
  { name = "O01", element = "O", type = "opls_801", charge = -0.39258, mass = 15.999 },
  { name = "H02", element = "H", type = "opls_806", charge = 0.1, mass = 1.008 },
  { name = "H03", element = "H", type = "opls_807", charge = -0.286165, mass = 1.008 },
]
bonds = [
  { atoms = [1, 0], form = "harmonic", r0 = 0.1229, k = 476976.0 },
]

[units]
energy = "kJ/mol"
length = "nm"
"""

OLD_CHARGES = [0.578745, -0.39258, 0.1, -0.286165]  # sums to 0
NEW_CHARGES = [0.60000001, -0.4, 0.05, -0.25000001]  # also sums to 0
NAMES = ["C00", "O01", "H02", "H03"]


def resp_doc(charges=NEW_CHARGES, names=NAMES, molecule="toymol"):
    return {
        "format": "ucmd-resp-charges",
        "format_version": 1,
        "molecule": molecule,
        "atom_names": list(names) if names is not None else None,
        "charges": list(charges),
        "total_charge": 0,
    }


def _masked(line: str) -> str:
    return ac._CHARGE.sub("charge = <Q>", line)


def test_round_trip_only_charges_change():
    out = ac.apply_charges(EC_LIKE_TOML, resp_doc())
    # the output parses and carries the new charges in the old order
    data = tomllib.loads(out)
    assert [a["name"] for a in data["atoms"]] == NAMES
    assert [a["charge"] for a in data["atoms"]] == pytest.approx(NEW_CHARGES, abs=1e-9)
    assert sum(a["charge"] for a in data["atoms"]) == pytest.approx(0.0, abs=1e-6)
    # byte-for-byte except the charge values: every line identical up to the charge token
    old_lines, new_lines = EC_LIKE_TOML.splitlines(), out.splitlines()
    assert len(old_lines) == len(new_lines)
    changed = [i for i, (a, b) in enumerate(zip(old_lines, new_lines, strict=True)) if a != b]
    assert len(changed) == len(NAMES)
    for i in changed:
        assert _masked(old_lines[i]) == _masked(new_lines[i])
        assert 'charge = ' in new_lines[i]
    assert all(a == b for i, (a, b) in enumerate(zip(old_lines, new_lines, strict=True))
               if i not in changed)
    # total charge preserved exactly, values written in plain decimal notation
    assert "charge = 0.6" in out and "charge = -0.25" in out


def test_accepts_json_string_and_preserves_total_charge():
    out = ac.apply_charges(EC_LIKE_TOML, json.dumps(resp_doc()))
    assert tomllib.loads(out)["atoms"][0]["charge"] == pytest.approx(0.60000001)


def test_refuses_name_mismatch():
    with pytest.raises(ValueError, match="atom names/order differ"):
        ac.apply_charges(EC_LIKE_TOML, resp_doc(names=["C00", "O01", "H03", "H02"]))
    with pytest.raises(ValueError, match="atom names/order differ"):
        ac.apply_charges(EC_LIKE_TOML, resp_doc(names=["C00", "O01", "H02", "X99"]))


def test_refuses_wrong_total_charge():
    bad = [0.7, -0.4, 0.05, -0.25]  # sums to 0.1
    with pytest.raises(ValueError, match="total charge moves"):
        ac.apply_charges(EC_LIKE_TOML, resp_doc(charges=bad))


def test_refuses_without_atom_names_and_on_format_mismatch():
    with pytest.raises(ValueError, match="no atom_names"):
        ac.apply_charges(EC_LIKE_TOML, resp_doc(names=None))
    doc = resp_doc()
    doc["format"] = "something-else"
    with pytest.raises(ValueError, match="expected a 'ucmd-resp-charges'"):
        ac.apply_charges(EC_LIKE_TOML, doc)
    doc = resp_doc()
    doc["format_version"] = 99
    with pytest.raises(ValueError, match="expected a 'ucmd-resp-charges'"):
        ac.apply_charges(EC_LIKE_TOML, doc)


def test_refuses_molecule_mismatch():
    with pytest.raises(ValueError, match="molecule mismatch"):
        ac.apply_charges(EC_LIKE_TOML, resp_doc(molecule="EMC"))


def test_refuses_nonstandard_atom_quoting():
    """A literal-string name is valid TOML but not the builder layout: refuse, no partial
    edit (the text walk must find exactly the atoms tomllib parses)."""
    broken = EC_LIKE_TOML.replace('name = "H02"', "name = 'H02'")
    assert tomllib.loads(broken)["atoms"][2]["name"] == "H02"  # valid TOML, same 4 atoms
    with pytest.raises(ValueError, match="atom entry 2 of the TOML text"):
        ac.apply_charges(broken, resp_doc())


def test_format_charge_plain_decimal():
    assert ac._format_charge(0.60000000) == "0.6"
    assert ac._format_charge(-0.39258000) == "-0.39258"
    assert ac._format_charge(0.0) == "0.0"
    assert ac._format_charge(-0.00000001) == "-0.00000001"


def test_cli_round_trip(tmp_path, monkeypatch):
    toml = tmp_path / "EC.toml"
    resp = tmp_path / "EC_resp.json"
    out = tmp_path / "EC_qm.toml"
    toml.write_text(EC_LIKE_TOML, encoding="utf-8")
    resp.write_text(json.dumps(resp_doc()), encoding="utf-8")
    monkeypatch.setattr(
        sys, "argv",
        ["apply_charges.py", "--toml", str(toml), "--resp", str(resp), "--out", str(out)],
    )
    ac.main()
    data = tomllib.loads(out.read_text(encoding="utf-8"))
    assert [a["charge"] for a in data["atoms"]] == pytest.approx(NEW_CHARGES, abs=1e-9)
