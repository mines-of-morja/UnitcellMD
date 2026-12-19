"""Tests for zeta_ecc.py: analytic cases and the ledger wiring (stdlib unittest)."""

from __future__ import annotations

import math
import sys
import unittest
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))  # so the documented command works from the repo root

from zeta_ecc import (
    LEDGER,
    dn_dT_from_ledger,
    ledger_inputs,
    load_entries,
    lorentz_lorenz,
    mix_linear,
    mix_lorentz_lorenz,
    slope_range_from_ledger,
    volume_fractions,
    zeta_from_n,
    zeta_gruber_solvent,
)


class ZetaFormula(unittest.TestCase):
    def test_kirby_jungwirth_value(self):
        # eps = 1.78 gives 1/sqrt(1.78) = 0.7495, the value quoted in the ion-model README (0.75).
        self.assertAlmostEqual(zeta_from_n(math.sqrt(1.78)), 1 / math.sqrt(1.78), places=12)
        self.assertAlmostEqual(zeta_from_n(math.sqrt(1.78)), 0.7495, places=4)

    def test_single_component_mixing_is_identity(self):
        n = 1.3754
        self.assertAlmostEqual(mix_linear([(n, 1.0)]), n, places=12)
        self.assertAlmostEqual(mix_lorentz_lorenz([(n, 1.0)]), n, places=12)

    def test_equal_indices_mix_to_the_same_index(self):
        parts = [(1.40, 0.3), (1.40, 0.7)]
        self.assertAlmostEqual(mix_linear(parts), 1.40, places=12)
        self.assertAlmostEqual(mix_lorentz_lorenz(parts), 1.40, places=12)

    def test_lorentz_lorenz_additivity(self):
        # The mixed Lorentz-Lorenz function is the volume-weighted sum of the components.
        parts = [(1.42, 0.25), (1.37, 0.75)]
        n_mix = mix_lorentz_lorenz(parts)
        lhs = lorentz_lorenz(n_mix)
        rhs = sum(phi * lorentz_lorenz(n) for n, phi in parts)
        self.assertAlmostEqual(lhs, rhs, places=12)

    def test_mixing_rules_agree_to_half_a_thousandth(self):
        # The two mixing rules differ by less than 0.0005 in zeta for EC:EMC (see the note).
        parts = [(1.4172, 0.247), (1.3754, 0.753)]
        z_lin = zeta_from_n(mix_linear(parts))
        z_ll = zeta_from_n(mix_lorentz_lorenz(parts))
        self.assertLess(abs(z_lin - z_ll), 5e-4)


class VolumeFractions(unittest.TestCase):
    def test_fractions_sum_to_one_and_follow_densities(self):
        phi = volume_fractions({"A": 0.5, "B": 0.5}, {"A": 1000.0, "B": 2000.0})
        self.assertAlmostEqual(sum(phi.values()), 1.0, places=12)
        self.assertAlmostEqual(phi["A"] / phi["B"], 2.0, places=12)  # denser B has less volume


class LedgerWiring(unittest.TestCase):
    def test_temperature_slope_is_negative_and_small(self):
        # Liquid refractive index falls with temperature; the DMC pair gives about -4e-4 per K.
        slope = dn_dT_from_ledger(load_entries(LEDGER))
        self.assertLess(slope, 0.0)
        self.assertGreater(slope, -1e-3)

    def test_ec_estimate_at_25_c_is_above_the_45_c_value(self):
        # Going down 20 K must raise the index, so the 25 C estimate is at least the 45 C value.
        entries = load_entries(LEDGER)
        n45 = ledger_inputs(entries)["nD_EC_318K"][0]
        n25 = n45 - 20.0 * dn_dT_from_ledger(entries)
        self.assertGreater(n25, n45)

    def test_inputs_come_from_the_ledger(self):
        entries = load_entries(LEDGER)
        x = ledger_inputs(entries)
        self.assertEqual(len(x["nD_DMC_25C"][0]), 5)
        self.assertAlmostEqual(x["nD_EMC_25C"][0], 1.3754, places=4)
        self.assertAlmostEqual(x["nD_EC_318K"][0], 1.4172, places=4)
        self.assertGreater(x["rho_EC_318K"], 1300.0)


class GruberTemperatures(unittest.TestCase):
    def test_zero_slope_gives_the_25_c_mixture(self):
        # With no temperature slope the estimate is the plain 30:35:35 Lorentz-Lorenz mixture.
        n_ec, n_dmc, n_emc = 1.42, 1.366, 1.375
        expected = zeta_from_n(mix_lorentz_lorenz([(n_ec, 0.30), (n_dmc, 0.35), (n_emc, 0.35)]))
        self.assertAlmostEqual(
            zeta_gruber_solvent(n_ec, n_dmc, n_emc, -20.0, 0.0), expected, places=12
        )

    def test_zeta_rises_with_temperature(self):
        # A negative dn/dT lowers the index on heating, so zeta = 1/n rises.
        args = (1.4172, 1.3663, 1.3754)
        z_cold = zeta_gruber_solvent(*args, -20.0, -4.3e-4)
        z_warm = zeta_gruber_solvent(*args, 45.0, -4.3e-4)
        self.assertGreater(z_warm, z_cold)

    def test_slope_spread_brackets_the_dmc_slope(self):
        entries = load_entries(LEDGER)
        lo, hi = slope_range_from_ledger(entries)
        self.assertLessEqual(lo, dn_dT_from_ledger(entries))
        self.assertGreaterEqual(hi, dn_dT_from_ledger(entries))
        self.assertLess(hi, 0.0)


if __name__ == "__main__":
    unittest.main()
