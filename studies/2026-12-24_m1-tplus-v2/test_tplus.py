"""Tests of tplus.py on made-up trajectories with a known answer (written before any real run was read).

    ucmd-analysis/.venv/bin/pytest studies/2026-12-24_m1-tplus-v2

Seven small fake runs of random walkers with prescribed correlations are analysed end to end through run.sh. Their
"v2.json" is computed by V-2's own `barycentric_coms` and `kappa_blocks`, so the kappa check is tested between the two
real code paths and not against tplus.py itself.
"""

import importlib.util
import json
import os
import shutil
import subprocess
import sys
from pathlib import Path

import h5py
import numpy as np
import pytest

HERE = Path(__file__).absolute().parent
spec = importlib.util.spec_from_file_location("tplus", HERE / "tplus.py")
tp = importlib.util.module_from_spec(spec)
spec.loader.exec_module(tp)

# -- the made-up liquid -----------------------------------------------------------------------------------------------
# Per 1x box; atoms per molecule 1, 2, 2, 2. Diffusivities in nm2/ps, the size of M1's.
COUNTS = {"Li": 8, "PF6": 8, "EC": 16, "EMC": 24}
MASSES = {"Li": [6.94], "PF6": [30.974, 113.990], "EC": [48.0, 40.062], "EMC": [60.0, 44.105]}
CHARGE = {"Li": 1, "PF6": -1, "EC": 0, "EMC": 0}
D_OWN = {"Li": 2.5e-5, "PF6": 7.0e-5, "EC": 13e-5, "EMC": 9e-5}
D_PAIR = 1.5e-5  # motion that Li i shares with PF6 i: L+- > 0
D_SHELL = 1.0e-5  # motion that Li i shares with EC i: the solvent frame differs from the lab frame
PAIRS_PER_NM3 = 0.598
FACTOR = {"1x": 1, "2x": 2, "8x": 3}  # small boxes; the third size is only called 8x
SEED = 20261224


def times_ps(frames: int = 2501) -> np.ndarray:
    """0 ... 10 ns every 4 ps as the engine writes it: a running sum of 1 fs steps. It gives v2.json's analysed_ps
    (9500.000001583428) and frame_ps (4.000000000814907) to the last digit."""
    return np.concatenate([[0.0], np.cumsum(np.full((frames - 1) * 4000, 0.001))[3999::4000]])


def write_h5md(path: Path, molecules: dict, volume_nm3: float, times: np.ndarray, dtype: str = "f4") -> None:
    """Molecules of two atoms get their atoms at fixed offsets from the centre of mass, so the centre is exact."""
    doc = {"components": [{"molecule_type": n, "count": x.shape[1]} for n, x in molecules.items()],
           "molecule_types": {n: {"formal_charge_e": CHARGE[n], "bonds": [], "atoms": [
               {"name": f"X{k}", "element": "X", "mass_amu": m, "charge_e": 0.75 * CHARGE[n] / len(MASSES[n])}
               for k, m in enumerate(MASSES[n])]} for n in molecules}}  # fmt: skip
    atoms = []
    for n, x in molecules.items():
        m = np.array(MASSES[n])
        offsets = np.linspace(0.0, 0.1, len(m))[:, None] * np.ones(3)
        offsets -= (m[:, None] * offsets).sum(axis=0) / m.sum()
        atoms.append((x[:, :, None, :] + offsets).reshape(len(times), -1, 3))
    steps = np.arange(len(times)) * 4000
    path.parent.mkdir(parents=True)
    with h5py.File(path, "w") as fh:
        boxes = np.tile(np.eye(3) * volume_nm3 ** (1 / 3), (len(times), 1, 1))
        for group, value in (("position", np.concatenate(atoms, axis=1).astype(dtype)), ("box/edges", boxes)):
            g = fh.create_group(f"particles/all/{group}")
            g["step"], g["time"], g["value"] = steps, times, value
        fh["parameters/ucmd/system_json"] = json.dumps(doc)


def walkers(rng: np.random.Generator, factor: int, frames: int) -> dict[str, np.ndarray]:
    def steps(d: float, n: int) -> np.ndarray:
        return rng.normal(0.0, np.sqrt(2 * d * 4.0), size=(frames, n, 3))

    n = COUNTS["Li"] * factor
    move = {k: steps(D_OWN[k], COUNTS[k] * factor) for k in COUNTS}
    pair, shell = steps(D_PAIR, n), steps(D_SHELL, n)
    move["Li"] += pair + shell
    move["PF6"] += pair
    move["EC"][:, :n] += shell
    box = (n / PAIRS_PER_NM3) ** (1 / 3)
    return {k: rng.uniform(0, box, size=(1, x.shape[1], 3)) + np.cumsum(x, axis=0) for k, x in move.items()}


def exact() -> dict[str, float]:
    """The prescribed answer. With <dS_i dS_j> = 6 C_ij t for the species sums S in the lab, the sums in a frame are
    B S, so L = B C B^T / (k_B T V)."""
    names = list(COUNTS)
    n = np.array([COUNTS[k] for k in names], dtype=float)
    m = np.array([sum(MASSES[k]) for k in names])
    cov = np.diag([n[0] * (D_OWN["Li"] + D_PAIR + D_SHELL), n[1] * (D_OWN["PF6"] + D_PAIR),
                   n[2] * D_OWN["EC"] + n[0] * D_SHELL, n[3] * D_OWN["EMC"]])  # fmt: skip
    cov[0, 1] = cov[1, 0] = n[0] * D_PAIR
    cov[0, 2] = cov[2, 0] = n[0] * D_SHELL
    volume = n[0] / PAIRS_PER_NM3
    out = {}
    for frame, weight in (("COM", np.ones(4)), ("SOL", np.array([0.0, 0.0, 1.0, 1.0]))):
        reference = m * weight / (m * weight * n).sum()  # velocity of the frame from the species sums
        b = np.eye(4)[:2] - n[:2, None] * reference
        lij = b @ cov @ b.T * 1e-6 / (tp.c.BOLTZMANN_J_PER_K * tp.v2.T_K * volume * 1e-27)
        out |= {f"L_pp_{frame}": lij[0, 0], f"L_mm_{frame}": lij[1, 1], f"L_pm_{frame}": lij[0, 1]}
        out[f"t_plus_{frame}"] = tp.t_plus(lij[0, 0], lij[1, 1], lij[0, 1])
        out["kappa_S_per_m"] = tp.c.ELEMENTARY_CHARGE_C**2 * (lij[0, 0] + lij[1, 1] - 2 * lij[0, 1])
    return out


@pytest.fixture(scope="module")
def fake(tmp_path_factory) -> dict:
    """Seven fake runs in V-2's folders, and the v2.json that V-2's own code makes of them."""
    root = tmp_path_factory.mktemp("tplus")
    rng, times, runs = np.random.default_rng(SEED), times_ps(), []
    for run, size in tp.run_list():
        study, system = run.split("/")
        path = root / "studies" / study / "runs" / system / "T20C/out/trajectory.h5"
        factor = FACTOR[size]
        write_h5md(path, walkers(rng, factor, len(times)), COUNTS["Li"] * factor / PAIRS_PER_NM3, times)
        d = tp.v2.barycentric_coms(path, tp.v2.SKIP_PS)
        t = d["times_ps"]
        kb = tp.v2.kappa_blocks(d["coms"]["Li"], d["coms"]["PF6"], float(np.median(np.diff(t))), d["volume_nm3"])
        runs.append({"run": run, "kappa": kb["kappa"], "kappa_NE_blocks": kb["kappa_NE"], "D_Li_blocks": kb["D_cat"],
                     "D_PF6_blocks": kb["D_an"], "analysed_ps": float(t[-1] - t[0])})  # fmt: skip
    (root / "v2.json").write_text(json.dumps({"runs": runs}))
    return {"root": root, "studies": root / "studies", "v2": root / "v2.json"}


def job(fake: dict, out: Path, reference: Path | None = None, studies: Path | None = None):
    env = os.environ | {"UCMD_ANALYSIS_PYTHON": sys.executable, "UCMD_STUDIES": str(studies or fake["studies"]),
                        "UCMD_RUNS_DIR": str(fake["root"] / "no-such-folder")}  # fmt: skip
    argv = ["bash", str(HERE / "run.sh"), "--out", str(out), "--reference", str(reference or fake["v2"])]
    return subprocess.run(argv, env=env, check=False, capture_output=True, text=True)


@pytest.fixture(scope="module")
def result(fake) -> dict:
    out = fake["root"] / "result/tplus.json"
    done = job(fake, out)
    assert done.returncode == 0, done.stderr
    return json.loads(out.read_text())


# -- end to end -------------------------------------------------------------------------------------------------------


def test_the_file_has_the_agreed_fields(result):
    ms, vs = {"mean", "sem"}, {"value", "se"}
    assert set(result) == {"study", "model", "system", "T_K", "c_mol_per_L", "estimator", "provenance", "omega_minus",
                           "omega_0", "runs", "pooled", "variants", "by_size"}  # fmt: skip
    assert result["estimator"] == {"skip_ps": 500.0, "blocks": 5, "fit_window_fraction": [0.1, 0.5],
                                   "charges": "formal",
                                   "pooling": "ratio of means over runs, jackknife over runs"}  # fmt: skip
    assert set(result["provenance"]) == {"ucmd_analysis_version", "ucmd_analysis_commit", "umbrella_commit"}
    assert [(r["run"], r["size"]) for r in result["runs"]] == tp.run_list()
    for r in result["runs"]:
        nested = {k for k, v in r.items() if isinstance(v, dict)}
        assert nested == {"L_pp_COM", "L_mm_COM", "L_pm_COM", "kappa_S_per_m", "kappa_NE_S_per_m", "t_plus_COM",
                          "t_plus_SOL"} and all(set(r[k]) == ms for k in nested)  # fmt: skip
        assert set(r) - nested == {"run", "size", "n_atoms", "analysed_ps", "trajectory_sha256", "kappa_v2_S_per_m"}
    pooled = {k: v for k, v in result["pooled"].items() if k != "n_runs"}
    assert set(pooled) == {"L_pp_COM", "L_mm_COM", "L_pm_COM", "L_pp_SOL", "L_mm_SOL", "L_pm_SOL", "kappa_S_per_m",
                           "kappa_NE_S_per_m", "sigma_plus_SOL_S_per_m", "sigma_minus_SOL_S_per_m", "t_plus_COM",
                           "t_plus_SOL"} and all(set(v) == vs for v in pooled.values())  # fmt: skip
    assert result["pooled"]["n_runs"] == 7
    assert set(result["variants"]["mean_of_ratios"]) == {"t_plus_SOL"}
    assert set(result["variants"]["without_m1_1x_s3"]) == {"t_plus_SOL", "kappa_S_per_m"}
    assert {k: v["n_runs"] for k, v in result["by_size"].items()} == {"1x": 3, "2x": 2, "8x": 2}


def test_the_prescribed_answer_comes_back(result):
    truth = exact()
    assert abs(truth["t_plus_SOL"] - truth["t_plus_COM"]) > 0.05  # the frames differ here
    for key, true in truth.items():
        got = result["pooled"][key]
        assert abs(got["value"] - true) < 3 * got["se"], key
    assert 0.02 < result["pooled"]["t_plus_SOL"]["se"] < 0.12
    total = sum(COUNTS[k] * sum(MASSES[k]) for k in COUNTS)
    assert result["omega_minus"] == pytest.approx(COUNTS["PF6"] * sum(MASSES["PF6"]) / total, rel=1e-12)
    assert result["c_mol_per_L"] == pytest.approx(PAIRS_PER_NM3 * 1e24 / tp.c.AVOGADRO_PER_MOL, rel=1e-6)


def test_kappa_equals_v2s_estimator_far_inside_the_tolerance(result, fake):
    for r, ref in zip(result["runs"], json.loads(fake["v2"].read_text())["runs"], strict=True):
        assert r["kappa_S_per_m"]["mean"] == pytest.approx(ref["kappa"], rel=1e-8)
        assert r["analysed_ps"] == ref["analysed_ps"] == 9500.000001583428  # v2.json's value for the real runs


def test_the_pooled_numbers_are_consistent(result):
    p = {k: v["value"] for k, v in result["pooled"].items() if k != "n_runs"}
    assert p["sigma_plus_SOL_S_per_m"] + p["sigma_minus_SOL_S_per_m"] == pytest.approx(p["kappa_S_per_m"], rel=1e-12)
    assert p["sigma_plus_SOL_S_per_m"] / p["kappa_S_per_m"] == pytest.approx(p["t_plus_SOL"], rel=1e-12)
    assert p["t_plus_SOL"] == pytest.approx((p["t_plus_COM"] - result["omega_minus"]) / result["omega_0"], abs=1e-12)
    kappas = [r["kappa_S_per_m"]["mean"] for r in result["runs"]]
    assert p["kappa_S_per_m"] == pytest.approx(np.mean(kappas), rel=1e-9)
    assert result["pooled"]["kappa_S_per_m"]["se"] == pytest.approx(np.std(kappas, ddof=1) / 7**0.5, rel=1e-6)


# -- refusals ---------------------------------------------------------------------------------------------------------


def test_an_existing_result_is_not_overwritten(fake):
    out = fake["root"] / "old.json"
    out.write_text("old")
    done = job(fake, out)
    assert done.returncode == 2 and "exists" in done.stderr and out.read_text() == "old"


@pytest.mark.parametrize("change", ["kappa", "swapped ions", "nan"])
def test_a_run_that_does_not_reproduce_v2_gives_no_result(fake, tmp_path, change):
    doc = json.loads(fake["v2"].read_text())
    run = doc["runs"][4]
    if change == "kappa":
        run["kappa"] *= 1 + 3e-6
    elif change == "nan":
        run["kappa"] = float("nan")
    else:
        run["D_Li_blocks"], run["D_PF6_blocks"] = run["D_PF6_blocks"], run["D_Li_blocks"]
    (tmp_path / "v2.json").write_text(json.dumps(doc))
    done = job(fake, tmp_path / "tplus.json", reference=tmp_path / "v2.json")
    assert done.returncode == 1 and not (tmp_path / "tplus.json").exists()
    assert "checks failed" in done.stderr and "m1_2x_s2" in done.stderr and "m1_2x_s1" not in done.stderr


def test_a_missing_or_unreadable_input_stops_the_job_by_name(fake, tmp_path):
    studies = tmp_path / "studies"
    for run, _ in tp.run_list():
        study, system = run.split("/")
        (studies / study / "runs").mkdir(parents=True, exist_ok=True)
        (studies / study / "runs" / system).symlink_to(fake["studies"] / study / "runs" / system)
    bad = studies / "2026-11-28_box-size-1M-nvt8x/runs/m1_8x_s1"
    bad.unlink()
    done = job(fake, tmp_path / "a.json", studies=studies)
    assert done.returncode == 2 and "m1_8x_s1: no trajectory" in done.stderr
    # /proc/self/mem opens and stats as a file, and its first read gives "Input/output error": the fault of #79
    (bad / "T20C/out").mkdir(parents=True)
    (bad / "T20C/out/trajectory.h5").symlink_to("/proc/self/mem")
    done = job(fake, tmp_path / "b.json", studies=studies)
    assert done.returncode == 2 and "cannot be read to the end" in done.stderr and "m1_8x_s1" in done.stderr
    assert not (tmp_path / "a.json").exists() and not (tmp_path / "b.json").exists()


# -- the parts --------------------------------------------------------------------------------------------------------


def test_the_first_frame_is_v2s_and_one_frame_later_would_be_noticed(fake, monkeypatch):
    path = next(fake["studies"].glob("*/runs/m1_1x_s1/T20C/out/trajectory.h5"))
    t = times_ps()
    assert tp.first_frame(path) == 125
    assert int(np.ceil(500.0 / (t[1] - t[0]))) == 126  # the rule of V-2's `trial_protocol`, not of its kappa
    good = tp.measure(path)["transport"]["kappa_S_per_m"]["mean"]
    monkeypatch.setattr(tp, "first_frame", lambda _: 126)
    late = tp.measure(path)["transport"]["kappa_S_per_m"]["mean"]
    assert abs(late / good - 1) > 100 * tp.REL_TOL


def test_constant_velocities_give_the_exact_t_plus(tmp_path):
    """All species drift at constant speed: t+ in the solvent frame is (v+ - v0)/(v+ - v-), by hand."""
    v = {"Li": 2e-3, "PF6": -1e-3, "EC": 5e-4, "EMC": 1e-4}  # nm/ps along x
    times = times_ps(1001)
    x = {n: np.zeros((len(times), COUNTS[n], 3)) for n in COUNTS}
    for n in COUNTS:
        x[n][:, :, 0] = v[n] * times[:, None]
    path = tmp_path / "run/trajectory.h5"
    write_h5md(path, x, 13.0, times, dtype="f8")
    m = tp.measure(path)
    m_ec, m_emc = (COUNTS[n] * sum(MASSES[n]) for n in ("EC", "EMC"))
    v0 = (m_ec * v["EC"] + m_emc * v["EMC"]) / (m_ec + m_emc)
    expected = (v["Li"] - v0) / (v["Li"] - v["PF6"])
    row = {f"{k}_COM": m["transport"][k] for k in tp.L_KEYS} | {"kappa_NE_S_per_m": {"mean": 0.0}}
    assert m["transport"]["t_plus_SOL"]["mean"] == pytest.approx(expected, abs=1e-9)
    assert tp.pooled_estimates([row], m["omega_minus"], m["omega_0"])["t_plus_SOL"] == pytest.approx(expected, abs=1e-9)
    assert tp.frame_error(m) < tp.FRAME_TOL


def row(lpp: float, lmm: float, lpm: float) -> dict:
    return {"L_pp_COM": {"mean": lpp}, "L_mm_COM": {"mean": lmm}, "L_pm_COM": {"mean": lpm},
            "kappa_NE_S_per_m": {"mean": 0.5}}  # fmt: skip


def test_pooling_is_the_ratio_of_means_and_survives_a_run_without_kappa():
    # omega_0 = 1 and omega_- = 0: no solvent recoil, so SOL = COM and the numbers can be checked by hand
    rows = [row(3e37, 5e37, 1e37), row(4e37, 4e37, 2e37), row(2.001e37, 2e37, 2e37)]  # the last has kappa close to 0
    p = tp.pooled_estimates(rows, 0.0, 1.0)
    assert p["t_plus_SOL"] == p["t_plus_COM"] == pytest.approx((2 + 2 + 0.001) / (6 + 4 + 0.001), rel=1e-9)
    ratios = [2 / 6, 2 / 4, 1.0]
    assert tp.mean_of_ratios(rows, 0.0, 1.0)["t_plus_SOL"] == pytest.approx(np.mean(ratios), rel=1e-6)
    assert p["L_pm_COM"] == pytest.approx(5e37 / 3) and p["kappa_NE_S_per_m"] == 0.5


def test_jackknife_by_hand():
    rows = [row(3e37, 5e37, 1e37), row(4e37, 4e37, 2e37), row(5e37, 6e37, 1e37)]
    p = tp.with_se(rows, tp.pooled_estimates, 0.0, 1.0)
    left_out = np.array([(2 + 4) / (4 + 9), (2 + 4) / (6 + 9), (2 + 2) / (6 + 4)])  # without run 1, 2, 3
    assert p["t_plus_SOL"]["value"] == pytest.approx(8 / 19)
    assert p["t_plus_SOL"]["se"] == pytest.approx(np.sqrt(2 / 3 * ((left_out - left_out.mean()) ** 2).sum()))
    assert p["L_pp_COM"]["se"] == pytest.approx(np.std([3e37, 4e37, 5e37], ddof=1) / 3**0.5)
    same = tp.with_se([rows[0]] * 3, tp.pooled_estimates, 0.12, 0.87)
    assert all(v["se"] <= 1e-12 * abs(v["value"]) for v in same.values())


def test_the_plan_is_v2s():
    ref = {r["run"]: r for r in json.loads(tp.V2_RESULT.read_text())["runs"]}
    assert [r for r, _ in tp.run_list()] == list(ref) and tp.OUTLIER in ref
    assert ref[tp.OUTLIER]["kappa"] == min(r["kappa"] for r in ref.values())
    assert all(key in r for r in ref.values() for key in tp.SAME_AS_V2.values())
    assert (tp.v2.T_K, tp.v2.SKIP_PS, tp.v2.BLOCKS) == (293.15, 500.0, 5)


def test_the_job_finds_its_python_when_the_study_is_a_link(tmp_path):
    """tools/study/runs_on_ext4.sh can move a study to another disk and leave a link; `..` must not follow it there."""
    here = Path(__file__).absolute().parent
    disk, workspace, data = tmp_path / "disk" / here.name, tmp_path / "workspace", tmp_path / "input"
    disk.mkdir(parents=True)
    shutil.copy(here / "run.sh", disk)
    (workspace / "studies").mkdir(parents=True)
    (workspace / "studies" / here.name).symlink_to(disk)
    python = workspace / "ucmd-analysis/.venv/bin/python"
    python.parent.mkdir(parents=True)
    python.write_text(f'#!/usr/bin/env bash\n[ "$2" = --inputs ] && echo "{data}" || echo analysed\n')
    python.chmod(0o755)
    data.write_text("x")
    command = ["bash", f"studies/{here.name}/run.sh"]
    done = subprocess.run(command, cwd=workspace, env={"PATH": "/usr/bin:/bin"}, capture_output=True, text=True, check=False)
    assert (done.returncode, done.stdout.splitlines()[-1:]) == (0, ["analysed"]), done.stderr
