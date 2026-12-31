"""torsion_scan.py without Psi4: grid, plan, symmetry, resume, provenance, report checks.

tools/oracle/.venv/bin/python -m pytest tools/qm/test_torsion_scan.py
"""

import hashlib
import json
import math
import sys
from pathlib import Path

import numpy as np
import pytest

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import pol_r1_common as c
import torsion_scan as ts

CFG, SCANS, CHECKS = ts.load_config()


# --- grid and plan -------------------------------------------------------------------------------
def test_default_grid_is_13_points_0_to_180() -> None:
    assert SCANS["DMC-phi"].grid == tuple(15.0 * k for k in range(13))
    assert SCANS["EMC-rotor"].grid == tuple(15.0 * k for k in range(9))


def test_full_circle_grid_and_refusals() -> None:
    g = ts.make_grid(-165.0, 180.0, 15.0)
    assert len(g) == 24 and g[0] == -165.0 and g[-1] == 180.0
    with pytest.raises(ValueError, match="divide"):
        ts.make_grid(0.0, 180.0, 14.0)
    with pytest.raises(ValueError, match="360"):
        ts.make_grid(-180.0, 180.0, 15.0)  # -180 and 180 are the same dihedral
    with pytest.raises(ValueError):
        ts.make_grid(0.0, 190.0, 10.0)


def test_point_keys_are_unique_and_sortable() -> None:
    g = ts.make_grid(-165.0, 180.0, 15.0)
    keys = [ts.point_key(x) for x in g]
    assert len(set(keys)) == len(g)
    assert ts.point_key(15.0) == "+015.0" and ts.point_key(-165.0) == "-165.0"


def test_plan_from_planar_background() -> None:
    g = SCANS["DMC-phi"].grid
    steps = ts.plan(g, -0.1, hysteresis=True)
    prim = [s for s in steps if s.pass_ == ts.PRIMARY]
    assert [s.target_deg for s in prim] == list(g)
    assert prim[0].source is None
    assert all(s.source == (ts.PRIMARY, s.target_deg - 15.0) for s in prim[1:])
    down = [s for s in steps if s.pass_ == ts.CHECK_DOWN]
    assert [s.target_deg for s in down] == list(g[-2::-1])
    assert down[0].source == (ts.PRIMARY, 180.0)
    assert not [s for s in steps if s.pass_ == ts.CHECK_UP]


def test_plan_from_gauche_background_goes_outwards_then_back() -> None:
    g = SCANS["EMC-chi"].grid
    steps = ts.plan(g, 81.4, hysteresis=True)
    prim = [s.target_deg for s in steps if s.pass_ == ts.PRIMARY]
    assert prim == [
        75.0,
        90.0,
        105.0,
        120.0,
        135.0,
        150.0,
        165.0,
        180.0,
        60.0,
        45.0,
        30.0,
        15.0,
        0.0,
    ]
    first_down = next(s for s in steps if s.pass_ == ts.PRIMARY and s.target_deg == 60.0)
    assert first_down.source == (ts.PRIMARY, 75.0)
    down = [s for s in steps if s.pass_ == ts.CHECK_DOWN]
    up = [s for s in steps if s.pass_ == ts.CHECK_UP]
    assert [s.target_deg for s in down] == [165.0, 150.0, 135.0, 120.0, 105.0, 90.0, 75.0]
    assert [s.target_deg for s in up] == [15.0, 30.0, 45.0, 60.0, 75.0]
    assert down[0].source == (ts.PRIMARY, 180.0) and up[0].source == (ts.PRIMARY, 0.0)
    assert down[1].source == (ts.CHECK_DOWN, 165.0) and up[1].source == (ts.CHECK_UP, 15.0)
    # every point but the two grid ends (where the check chains start) is visited from the other side
    assert {s.target_deg for s in down + up} == set(g) - {0.0, 180.0}
    assert not [s for s in ts.plan(g, 81.4, hysteresis=False) if s.pass_ != ts.PRIMARY]


# --- config and symmetry -------------------------------------------------------------------------
def test_config_status_and_r1_minima_levels() -> None:
    # The status names who decided what: levels and grids by the author's go (2026-12-31, design §5
    # Q2), the check thresholds still proposed.
    assert "the author's go to queue, 2026-12-31" in CFG["status"]
    assert "check thresholds proposed" in CFG["status"]
    for sp in ("DMC", "EMC"):
        doc = json.loads((HERE / f"results/r1_minima_{sp}.json").read_text())
        low = doc["conformers"][doc["lowest"]]
        assert CFG["levels"]["geometry"] == low["opt"]["level"]
        assert CFG["levels"]["energy"] == low["desc"]["level"]


@pytest.mark.parametrize("species", ["DMC", "EMC"])
def test_fitted_scans_are_the_carbonate_dihedrals(species: str) -> None:
    """The config's fitted scans are pol_r1_common.carbonate_dihedrals, DMC's equivalent side once."""
    bg = ts.load_background(species, "cis-cis" if species == "DMC" else "cc-g")
    want = {tuple(bg.names[i] for i in d) for d in c.carbonate_dihedrals(bg.elements, bg.bonds)}
    have = {d.atoms for d in SCANS.values() if d.species == species and d.fitted}
    covered = set(have)
    for d in have:
        q = ts.resolve(bg.names, bg.bonds, d)
        covered |= {
            tuple(bg.names[i] for i in e) for e in ts.equivalent_dihedrals(bg.elements, bg.bonds, q)
        }
    assert covered == want
    assert len(have) == (1 if species == "DMC" else 3)


def test_dmc_sides_equivalent_emc_sides_not() -> None:
    d = ts.load_background("DMC", "cis-cis")
    q = ts.resolve(d.names, d.bonds, ("O02", "C00", "O03", "C04"))
    assert [[d.names[i] for i in e] for e in ts.equivalent_dihedrals(d.elements, d.bonds, q)] == [
        ["O02", "C00", "O01", "C05"]
    ]
    e = ts.load_background("EMC", "cc-g")
    for atoms in (
        ("O02", "C00", "O03", "C04"),
        ("O02", "C00", "O01", "C05"),
        ("C00", "O01", "C05", "C06"),
    ):
        assert (
            ts.equivalent_dihedrals(e.elements, e.bonds, ts.resolve(e.names, e.bonds, atoms)) == []
        )


def test_resolve_refuses_unbonded_chain() -> None:
    d = ts.load_background("DMC", "cis-cis")
    with pytest.raises(ValueError, match="not bonded"):
        ts.resolve(d.names, d.bonds, ("O02", "C00", "C04", "O03"))


@pytest.mark.parametrize(
    ("scan", "ok"),
    [("DMC-phi", True), ("EMC-chi", True), ("EMC-phi_me", False), ("EMC-phi_et", False)],
)
def test_mirror_symmetry_of_the_backgrounds(scan: str, ok: bool) -> None:
    """−φ mirrors φ only on a planar background; cc-g's χ = 81° breaks it for EMC's φ scans."""
    d = SCANS[scan]
    bg = ts.load_background(d.species, d.background)
    q = ts.resolve(bg.names, bg.bonds, d.atoms)
    assert (
        ts.mirror_info(bg.elements, bg.bonds, bg.xyz_angstrom, q, CHECKS.mirror_tolerance_deg)["ok"]
        is ok
    )


# --- driver with a fake backend --------------------------------------------------------------------
class FakeBackend:
    """Returns the start geometry as the optimum (it already holds the target dihedral) and an
    analytic energy of the scanned dihedral; counts calls; can drift the frozen dihedral."""

    geom_level = "b3lyp5-d3bj/def2-svp"
    energy_level = "m06-2x/aug-cc-pvtz"

    def __init__(self, bonds, quad, drift_deg: float = 0.0, offset: float = -343.0) -> None:
        self.bonds, self.quad, self.drift, self.offset = bonds, quad, drift_deg, offset
        self.n_opt = self.n_energy = 0
        self.targets: list[float] = []

    def e(self, xyz) -> float:
        phi = math.radians(c.dihedral(np.asarray(xyz), *self.quad))
        return self.offset + 0.005 * (1 - math.cos(phi)) + 0.001 * (1 - math.cos(2 * phi))

    def optimize(self, elements, xyz, charge, frozen):
        assert tuple(frozen) == tuple(self.quad)
        self.n_opt += 1
        x = np.asarray(xyz)
        self.targets.append(c.dihedral(x, *self.quad))
        if self.drift:
            x = c.set_dihedral(x, self.bonds, *self.quad, c.dihedral(x, *self.quad) + self.drift)
        return {
            "level": self.geom_level,
            "energy_hartree": self.e(x),
            "xyz_angstrom": x.tolist(),
            "wall_s": 0.0,
        }

    def energy(self, elements, xyz, charge):
        self.n_energy += 1
        return {"level": self.energy_level, "energy_hartree": self.e(xyz) - 0.4, "wall_s": 0.0}


def _setup(scan: str = "DMC-phi", drift: float = 0.0):
    d = SCANS[scan]
    bg = ts.load_background(d.species, d.background)
    q = ts.resolve(bg.names, bg.bonds, d.atoms)
    return d, bg, FakeBackend(bg.bonds, q, drift)


def test_start_geometries_hold_the_grid_value() -> None:
    d, bg, fb = _setup("EMC-chi")
    res: dict = {}
    ts.run_scan(d, bg, fb, res, lambda: None, CHECKS, log=lambda *a, **k: None)
    want = [s.target_deg for s in ts.plan(d.grid, res["background_dihedral_deg"], True)]
    assert len(fb.targets) == len(want) == 13 + 12
    assert all(ts.angle_change(a, b) < 1e-9 for a, b in zip(fb.targets, want, strict=True))
    assert fb.n_energy == 13  # single points on the primary chain only


def test_resume_skips_finished_points_and_keeps_them(tmp_path: Path) -> None:
    d, bg, fb = _setup()
    out = tmp_path / "scan.json"
    res: dict = {}

    def save() -> None:
        out.write_text(json.dumps(res))

    assert ts.run_scan(d, bg, fb, res, save, CHECKS, max_steps=3, log=lambda *a, **k: None) == 3
    first = json.loads(out.read_text())
    assert len(first["points"][ts.PRIMARY]) == 3 and fb.n_energy == 3
    res = json.loads(out.read_text())
    fb2 = FakeBackend(fb.bonds, fb.quad)
    assert ts.run_scan(d, bg, fb2, res, save, CHECKS, log=lambda *a, **k: None) == 10
    assert fb2.n_opt == 10 and fb2.n_energy == 10
    for k, r in first["points"][ts.PRIMARY].items():
        assert res["points"][ts.PRIMARY][k] == r
    assert (
        ts.run_scan(
            d, bg, FakeBackend(fb.bonds, fb.quad), res, save, CHECKS, log=lambda *a, **k: None
        )
        == 0
    )


def test_energy_added_on_resume_after_a_geometry_only_run() -> None:
    d, bg, fb = _setup()
    res: dict = {}
    ts.run_scan(d, bg, fb, res, lambda: None, CHECKS, energy=False, log=lambda *a, **k: None)
    assert fb.n_energy == 0 and fb.n_opt == 13
    fb2 = FakeBackend(fb.bonds, fb.quad)
    ts.run_scan(d, bg, fb2, res, lambda: None, CHECKS, log=lambda *a, **k: None)
    assert fb2.n_opt == 0 and fb2.n_energy == 13


def test_resume_refuses_a_changed_definition() -> None:
    d, bg, fb = _setup()
    res: dict = {}
    ts.run_scan(d, bg, fb, res, lambda: None, CHECKS, max_steps=1, log=lambda *a, **k: None)
    other = ts.ScanDef(**{**ts.asdict(d), "grid": ts.make_grid(0.0, 180.0, 30.0)})
    with pytest.raises(ValueError, match="differs"):
        ts.run_scan(other, bg, fb, res, lambda: None, CHECKS, log=lambda *a, **k: None)
    smoke = ts.ScanDef(**{**ts.asdict(d), "geom_level": "hf/sto-3g"})
    with pytest.raises(ValueError, match="differs"):
        ts.run_scan(smoke, bg, fb, res, lambda: None, CHECKS, log=lambda *a, **k: None)


def test_drift_of_the_frozen_dihedral_stops_the_scan() -> None:
    d, bg, fb = _setup(drift=1.0)
    res: dict = {}
    with pytest.raises(RuntimeError, match="frozen dihedral"):
        ts.run_scan(d, bg, fb, res, lambda: None, CHECKS, log=lambda *a, **k: None)
    assert len(res["rejected"]) == 1 and not res["points"][ts.PRIMARY]


def test_provenance_of_a_run(monkeypatch: pytest.MonkeyPatch) -> None:
    d, bg, fb = _setup()
    res: dict = {}
    ts.run_scan(d, bg, fb, res, lambda: None, CHECKS, max_steps=1, log=lambda *a, **k: None)
    src = HERE / "results/r1_minima_DMC.json"
    assert res["scan"]["background"] == {"conformer": "cis-cis", "source": "tools/qm/results/r1_minima_DMC.json",
                                         "sha256": hashlib.sha256(src.read_bytes()).hexdigest()}  # fmt: skip
    assert res["scan"]["geom_level"] == "b3lyp5-d3bj/def2-svp" and res["indices"] == [2, 0, 3, 4]
    assert res["equivalent"] == [["O02", "C00", "O01", "C05"]] and res["mirror"]["ok"] is True
    monkeypatch.setenv("UCMD_GIT_HEAD", "abc123")
    monkeypatch.setenv("UCMD_PSI4_IMAGE", "ucmd-psi4:1.9.1-d3")
    p = ts.provenance(["run", "--scan", "DMC-phi"], 12, "1.9.1")
    assert p["git_head"] == "abc123" and p["image"] == "ucmd-psi4:1.9.1-d3" and p["threads"] == 12
    assert p["argv"] == ["run", "--scan", "DMC-phi"] and p["psi4"] == "1.9.1" and "started" in p


# --- report ---------------------------------------------------------------------------------------
def test_end_point_check_finds_dmc_cis_trans() -> None:
    """A scan point that is r1_minima's cis-trans geometry and energy reproduces its gap exactly."""
    d, bg, fb = _setup()
    res: dict = {}
    ts.run_scan(d, bg, fb, res, lambda: None, CHECKS, energy=False, log=lambda *a, **k: None)
    ct = bg.minima["conformers"]["cis-trans"]
    rec = res["points"][ts.PRIMARY]["+180.0"]
    rec["opt"]["xyz_angstrom"] = ct["opt"]["xyz_angstrom"]
    rec["opt"]["energy_hartree"] = ct["opt"]["energy_hartree"]
    rec["energy"] = {"energy_hartree": ct["desc"]["energy_hartree"] + 0.1 / c.KJMOL_PER_HARTREE}
    ends = [e for e in ts.endpoints(res, CHECKS) if e["conformer"] == "cis-trans"]
    assert len(ends) == 1 and ends[0]["phi_deg"] == 180.0
    assert ends[0]["geom_gap_scan_kjmol"] == pytest.approx(10.79, abs=0.01)
    assert ends[0]["geom_gap_scan_kjmol"] == pytest.approx(
        ends[0]["geom_gap_r1_minima_kjmol"], abs=1e-9
    )
    assert ends[0]["energy_gap_scan_kjmol"] - ends[0][
        "energy_gap_r1_minima_kjmol"
    ] == pytest.approx(0.1, abs=1e-6)
    assert ends[0]["geom_pass"] and ends[0]["energy_pass"]


def test_hysteresis_flags_a_basin_jump() -> None:
    d, bg, fb = _setup("EMC-chi")
    res: dict = {}
    ts.run_scan(d, bg, fb, res, lambda: None, CHECKS, energy=False, log=lambda *a, **k: None)
    assert not any(h["flag"] for h in ts.hysteresis(res, CHECKS))
    res["points"][ts.CHECK_DOWN]["+120.0"]["opt"]["energy_hartree"] += 1.5 / c.KJMOL_PER_HARTREE
    flags = [(h["pass"], h["phi_deg"]) for h in ts.hysteresis(res, CHECKS) if h["flag"]]
    assert flags == [(ts.CHECK_DOWN, 120.0)]


def test_profile_relative_to_r1_minima_lowest() -> None:
    d, bg, fb = _setup()
    res: dict = {}
    ts.run_scan(d, bg, fb, res, lambda: None, CHECKS, max_steps=1, log=lambda *a, **k: None)
    rec = res["points"][ts.PRIMARY]["+000.0"]
    low = bg.minima["conformers"]["cis-cis"]
    rec["opt"]["energy_hartree"] = low["opt"]["energy_hartree"]
    rec["energy"]["energy_hartree"] = low["desc"]["energy_hartree"]
    (row,) = ts.profile(res)
    assert row["rel_geom_kjmol"] == pytest.approx(0.0, abs=1e-9)
    assert row["rel_energy_kjmol"] == pytest.approx(0.0, abs=1e-9)
