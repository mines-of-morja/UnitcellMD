"""Tests of the target table: hand-checked points, and every number traceable to the ledger."""

import json

import build_targets as b
import pytest

T20 = 20 + b.ZERO_CELSIUS_K


def one(**want):
    hits = [r for r in b.ROWS if all(r[k] == x for k, x in want.items())]
    assert len(hits) == 1, (want, len(hits))
    return hits[0]


def test_kappa_1m_20c_by_hand():
    # exp(1000/293.15) = 30.302; prefactor 0.521 (1 + 293.15 - 228) = 34.464;
    # numerator 1 - 1.06 + 0.353 (1 - 0.00359 * 30.302) = 0.25460; denominator 1 + 0.00148 * 30.302
    # = 1.04485; kappa = 34.464 * 0.25460 / 1.04485 = 8.398 mS/cm = 0.8398 S/m
    assert one(target="T3", c_mol_per_L=1.0, T_C=20)["value"] == pytest.approx(0.8398, abs=1e-4)


def test_kappa_away_from_1m_by_hand():
    # At c = 1 the powers of c cannot be told apart, so check c = 2 M, 20 C too:
    # numerator 1 - 1.06 * 1.41421 + 0.353 * 0.89122 * 2 = 0.13014;
    # denominator 1 + 16 * 0.00148 * 30.302 = 1.71755;
    # kappa = 34.464 * 2 * 0.13014 / 1.71755 = 5.223 mS/cm
    assert one(target="T3", c_mol_per_L=2.0, T_C=20)["value"] == pytest.approx(0.5223, abs=2e-4)


def test_density_by_hand():
    # 1.41 + 0.0912 - 0.00109 * 293.15 = 1.18167
    assert one(target="T1", c_mol_per_L=1.0, T_C=20)["value"] == pytest.approx(1.18167, abs=1e-5)


def test_tdf_by_hand():
    # Eq. 21 at 20 C, c = 2: 0.665 * 4 - 0.257 * 2 + 1.03 = 3.176
    got = one(target="T5", c_mol_per_L=2.0, T_C=20, primary=True)["value"]
    assert got == pytest.approx(3.176, abs=1e-6)


def test_salt_diffusion_by_hand():
    # ln(D / 1e-6 cm2/s) = ln 1010 + 1.01 - 1560/293.15 - 487/293.15
    #                    = 6.91771 + 1.01000 - 5.32151 - 1.66127 = 0.94493; D = 2.5726e-6 cm2/s
    got = one(quantity="binary (salt) diffusion coefficient D+-", c_mol_per_L=1.0, T_C=20)["value"]
    assert got == pytest.approx(2.5726e-10, rel=1e-4)


def test_nyman_sign_and_consistency():
    # Table 3's misprinted numerator is negative at 1 M; Fig. 9's is not (Fig. 13 shows about 2)
    assert b.nyman_tdf(1.0) == pytest.approx(1.99, abs=0.005)
    q = b.v("nyman2008_table3_transport_25C")["TDF_as_printed"]
    assert sum(q["numerator"].values()) < 0
    for c in (0.2, 1.0, 2.0):
        den = sum(x * c ** int(k[1:]) for k, x in q["denominator"].items())
        assert den == pytest.approx(1 - b.nyman_poly("tplus_EC_EMC", c), abs=1e-9)


def test_emc_dh_vap_agrees_with_the_committed_script():
    import goldberg_dh

    got = one(target="T7", quantity="enthalpy of vaporization", system="EMC (neat)")["value"]
    assert got == pytest.approx(goldberg_dh.dh_vap_kj_mol("EMC", 298.15), abs=1e-3)


def test_rounding_of_the_density_fit():
    # half a unit in the third digit: 0.005 + 0.00005 * 1 + 0.000005 * 293.15 = 0.0065
    assert b.rounding(b.density_eq_s1, b.LF_RHO, 1.0, T20) == pytest.approx(0.00652, abs=1e-5)


def test_every_row_is_traceable():
    for r in b.ROWS:
        if r["kind"] == "gap":
            assert r["value"] is None and r["ledger_id"] is None and r["note"], r
            continue
        assert r["value"] is not None and r["ledger_id"] in b.LIT, r
        assert r["kind"] in {"measured", "quoted", "fit", "derived"}, r
        assert r["kind"] not in {"fit", "derived"} or r["equation"], r


def test_at_most_one_primary_per_state_point():
    seen = set()
    for r in b.ROWS:
        if r["primary"]:
            key = tuple(
                r[k] for k in ("quantity", "system", "c_mol_per_L", "molality_mol_per_kg", "T_C")
            )
            assert key not in seen, key
            seen.add(key)


def test_every_target_has_a_band_and_rows():
    assert {r["target"] for r in b.ROWS} == set(b.BANDS) == {f"T{i}" for i in range(1, 9)}


def test_committed_table_is_current():
    assert b.OUT.read_text(encoding="utf-8") == b.render()
    json.loads(b.render())
