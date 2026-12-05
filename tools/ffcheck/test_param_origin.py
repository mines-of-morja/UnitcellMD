"""param_origin.py on synthetic packages (standard library only).

tools/oracle/.venv/bin/python -m pytest tools/ffcheck/test_param_origin.py
"""

import json
import sys
from pathlib import Path

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parent))
import param_origin as po

TABLE = json.loads(po.TABLE.read_text())


def fs(component, source_id):
    return {"component": component, "source_id": source_id}


def m1_provenance(factor=0.75):
    return {
        "forcefield_sources": [
            fs("Li", "library:opls-aa-carbonates/Li@1"),
            fs("PF6", "library:opls-aa-carbonates/PF6@1"),
            fs("EC", "gromacs-top:ec-oplsaa-explicit.itp#EC@sha256:c2b707f651294e28"),
            fs("EMC", "library:opls-aa-carbonates/EMC@1"),
        ],
        "transforms": [
            {"kind": "charge_scale", "component": "Li", "factor": factor},
            {"kind": "charge_scale", "component": "PF6", "factor": factor},
        ],
    }


def write_pkg(root, rel, prov):
    d = root / rel
    d.mkdir(parents=True)
    (d / "system.json").write_text(json.dumps({"provenance": prov}))
    return d


def test_m1_baseline_has_no_qm_term_and_zeta_is_transport_fitted():
    rows = po.classify(m1_provenance(), TABLE)
    by = {(r["component"], r["term"]): r for r in rows}
    assert ("Li", "bonded") not in by  # an ion has no bonded terms
    assert by[("Li", "charges")]["class"] == "transport-fitted"
    assert by[("PF6", "charges")]["class"] == "transport-fitted"
    assert by[("EC", "lj")]["class"] == "experiment"
    s = po.summary(rows)
    assert s["terms"] == 11 and s["qm_share"] == 0.0
    assert s["by_class"]["transport-fitted"] == 2


def test_unknown_source_and_unknown_transform_are_reported_not_guessed():
    prov = m1_provenance(factor=0.8)
    prov["forcefield_sources"].append(fs("DMC", "ligpargen:something"))
    rows = po.classify(prov, TABLE)
    by = {(r["component"], r["term"]): r for r in rows}
    assert by[("Li", "charges")]["class"] == "unknown"  # 0.8 has no rule
    assert all(by[("DMC", t)]["class"] == "unknown" for t in ("charges", "lj", "bonded"))


def test_derived_from_chain_is_followed(tmp_path):
    write_pkg(tmp_path, "a/built.ucsys", {"forcefield_sources": [fs("Li", "x")]})
    write_pkg(tmp_path, "b/derived.ucsys", {"derived_from": {"package": "a/built.ucsys"}})
    prov, chain = po.builder_provenance(tmp_path / "b/derived.ucsys", repo=tmp_path)
    assert prov["forcefield_sources"][0]["component"] == "Li" and len(chain) == 2


def test_embedded_provenance_is_followed(tmp_path):
    inner = {"created_by": "ucmd-builder", "forcefield_sources": [fs("EC", "y")]}
    write_pkg(tmp_path, "m/min.ucsys", {"created_by": "ucmd minimize", "derived_from": inner})
    write_pkg(tmp_path, "n/scaled.ucsys", {"derived_from": {"package": "m/min.ucsys"}})
    prov, chain = po.builder_provenance(tmp_path / "n/scaled.ucsys", repo=tmp_path)
    assert prov["forcefield_sources"][0]["component"] == "EC"
    assert chain[-1] == "(embedded provenance)" and len(chain) == 3


def test_broken_chain_raises(tmp_path):
    write_pkg(tmp_path, "b/derived.ucsys", {"derived_from": {"package": "gone.ucsys"}})
    with pytest.raises(FileNotFoundError):
        po.builder_provenance(tmp_path / "b/derived.ucsys", repo=tmp_path)
    write_pkg(tmp_path, "c/orphan.ucsys", {"notes": "no sources"})
    with pytest.raises(ValueError):
        po.builder_provenance(tmp_path / "c/orphan.ucsys", repo=tmp_path)


def test_every_table_claim_has_a_class_and_a_citation_or_is_formal():
    classes = {"qm", "experiment", "mixed", "transport-fitted", "formal", "open"}
    for rule in TABLE["sources"]:
        for term in TABLE["terms"]:
            e = rule.get(term)
            if e is None:
                continue
            assert e["class"] in classes
            assert e["citation"] or e["class"] == "formal"
    for tr in TABLE["transforms"]:
        assert tr["class"] in classes and tr["citation"]
