"""GRU-2: the generated recipes reproduce the composition table of the design (run: pytest studies/2026-12-12_gruber-campaign)."""

from __future__ import annotations

import tomllib
from pathlib import Path

import pytest

from make_recipes import SEEDS, plan, points, recipe, stem

HERE = Path(__file__).resolve().parent
P = plan()
CASES = [(c, n, r) for c, n in points(P) for r in SEEDS]


def parsed(c: float, n: int, r: int) -> dict:
    return tomllib.loads(recipe(P, c, n, r))


def counts(doc: dict) -> dict[str, int]:
    return {x["name"]: x["count"] for x in doc["component"]}


def test_there_are_eleven_points_in_three_replicas() -> None:
    assert len(points(P)) == 11 and len(CASES) == 33
    assert (1.0, 1000) in points(P) and (1.0, 500) in points(P)


@pytest.mark.parametrize(("c", "n", "r"), CASES)
def test_counts_equal_the_plan_numbers(c: float, n: int, r: int) -> None:
    want = P.composition(c, n)
    got = counts(parsed(c, n, r))
    assert got == {"Li": want["LiPF6"], "PF6": want["LiPF6"], **{k: want[k] for k in ("EC", "DMC", "EMC", "VC")}}


@pytest.mark.parametrize(("c", "n", "r"), CASES)
def test_the_box_is_neutral_and_reaches_the_nominal_concentration(c: float, n: int, r: int) -> None:
    doc = parsed(c, n, r)
    k = counts(doc)
    assert k["Li"] == k["PF6"]
    assert k["EC"] + k["DMC"] + k["EMC"] == pytest.approx(n, abs=2)
    want = P.composition(c, n)
    assert want["c_at_rho_exp"] == pytest.approx(c, rel=0.05)  # design: within 5 %
    assert abs(want["w_VC"] - P.W_VC) < 0.0015  # within 0.15 % absolute
    assert doc["box"]["length_nm"] == pytest.approx(want["edge_nm"], abs=0.006)
    assert doc["seed"] == SEEDS[r] and doc["name"] == stem(c, n, r)


def test_the_files_on_disk_are_what_the_generator_writes() -> None:
    for c, n, r in CASES:
        path = HERE / "recipes" / f"{stem(c, n, r)}.toml"
        assert path.read_text(encoding="utf-8") == recipe(P, c, n, r), path.name
    assert len(list((HERE / "recipes").glob("*.toml"))) == len(CASES)


def test_the_one_molar_recipe_is_the_old_study_with_the_new_composition() -> None:
    doc = parsed(1.0, 1000, 1)
    assert counts(doc) == {"Li": 88, "PF6": 88, "EC": 374, "DMC": 345, "EMC": 281, "VC": 19}
    assert doc["component"][0]["charge_scale"] == 0.75
