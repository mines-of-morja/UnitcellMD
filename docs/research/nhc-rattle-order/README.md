# Thermostat before RATTLE: the displayed temperature of constrained Nosé–Hoover and CSVR runs (2026-12-27)

- **Label:** exploration, evidence for the proposed amendment [E2.5 §7](../../design/E2.5.md). A toy port in NumPy,
  CPU only, about five minutes; no engine build or run, no queue job.
- **Question:** the cancelled A1.7 target-2 run (3 mol/kg NaCl in rigid SPC/E, Nosé–Hoover chain, 2 fs, GPU bridge)
  read 280.6 K against 298.15 K (`studies/2026-11-27_a17-nacl-jc-spce`, README "Status"). The study plan on branch
  `claude/25-mester-nacl-target` (README §4.3) proposes the operator order as the cause. Does the order of E2.5 §2 bias
  the displayed temperature, by how much, and does reordering remove it?

## 1. The order in the code (origin/main, read only)

- **Engine** `crates/ucmd-md/src/dynamics.rs`, `step_with`, the non-middle branch (Nosé–Hoover chain and CSVR):
  `thermostat.apply` (½) → `kick` (½) → `drift_into` → `shake` → `evaluate` → `kick` (½) → **`thermostat.apply` (½)**
  → COM removal → **`rattle`**. The BAOAB branch is not affected: there R follows O, and the heat is booked from a
  projected copy.
- **Bridge** `bridge/src/ucmd_bridge/integrators.py`, `nose_hoover_chain`: `_chain` → `_kick` → `_drift` (with
  `addConstrainPositions`) → `_kick` → **`_chain`** (`addComputeSum("twoK", "m*v*v")`) →
  **`addConstrainVelocities`**. The same in `c2cc427`, the cancelled run's bridge (the diff since touches no line of
  this function). The bridge refuses CSVR.
- **N_f** is the same for the chain and the display in both backends (`3N − N_c − 3`), so a degrees-of-freedom
  mismatch is not the cause; it would also give a factor (about 0.68 here), not 6 %.

## 2. Prediction (written before the run)

After the second half kick the velocities v\* are off the constraint surface. R removes their normal part,
v\* − Rv\* = −(Δt/2) M⁻¹ g, with g the RATTLE constraint force, which to leading order is the exact constraint force
(|v_ij|² + r_ij·(a_i − a_j) = 0). In the mass metric

    K(v*) = K(Rv*) + K_n,   K_n = (Δt²/8) Σ_i |g_i|²/m_i.

The first O(½) of each step reads the on-step K, the second reads K + K_n. A Nosé–Hoover chain holds the time average
of what it reads at N_f k_B T₀/2 (ξ₁ is bounded), so

    T_on = T₀ − ⟨K_n⟩/(N_f k_B) = T₀ − ΔT_c/2,   ΔT_c = (Δt²/4)⟨Σ_i |g_i|²/m_i⟩/(N_f k_B).

ΔT_c is ADR 0020's ΔT_half with the constraint forces in place of the total forces; it scales as Δt². CSVR gives the
same to first order in K_n/K. The scaling is uniform, so the molecule-centre temperature moves by the same amount:
T_com − T_on does not change. Without constraints K_n = 0, and nothing changes.

**Size for the cancelled run.** 17.55 K low needs ΔT_c = 35.1 K at 2 fs, i.e. ⟨Σ|g|²/m⟩ ≈ 1.75·10⁶
(kJ mol⁻¹ nm⁻¹)² amu⁻¹ per water (N_f ≈ 6 per water; the 432 ions dilute it by 5 %). That is an RMS constraint force of
about 0.9·10³ kJ mol⁻¹ nm⁻¹ on each H along its O–H bond. Order-of-magnitude cross-check (*mine*): SPC/Fw's O–H bond is
about 0.002 nm longer in the liquid than its r₀, with k_b ≈ 4.4·10⁵ kJ mol⁻¹ nm⁻²; the mean force that stretches it is
then about 0.9·10³ kJ mol⁻¹ nm⁻¹ (the bond lengths from memory of Wu, Tepper, Voth 2006, not checked against
the paper). In rigid water the constraint carries that force. So the size is right; this toy cannot
give the SPC/E number.

**Why V-3's arm X saw little.** C–H constraints carry no hydrogen-bond tension: angle and torsion forces on an H are
perpendicular to its bond, and the centripetal term is about 50 nm/ps² against roughly 10³ for water's H. My estimate
(*mine*) is ΔT_c/2 ≈ 0.1 K at 2 fs. Measured (`studies/2026-11-28_v3-thermo-consistency/result.json`): displayed
T − T₀ = −0.087 ± 0.042 K (`xh-nhc-2fs`) and −0.044 ± 0.037 K (`xh-nhc-1fs`), against +0.019 ± 0.031 K for the
unconstrained `nhc-tau0p1`. That is consistent with a deficit of about 0.1 K, and it cannot test the size.

## 3. The toy

`nhc_rattle_order.py` (model, port and reading in its docstring): 512 rigid water-shaped triatomics, each atom tied to its
own site by κ|Δ|²/2 + η|Δ|⁴/4 (κ = 3·10⁴ kJ mol⁻¹ nm⁻², η = 10⁷ kJ mol⁻¹ nm⁻⁴), the H sites 0.02 nm beyond the bond
bond
ends, the O site placed so that the start geometry has no net force or torque. **Test values, no physical claim:** they give a mean constraint tension of about 700 kJ mol⁻¹ nm⁻¹ on each H and
librations near 900 cm⁻¹, the same order as liquid water. N_f = 6 per molecule. T₀ = 298.15 K, τ = 0.1 ps (chain of 3;
CSVR the same τ). 1 ps discarded, 10 ps measured, at 2 and 1 fs. Errors: SE from 10 contiguous blocks. *(First
written as 2 + 20 ps; halved before any result was read, because the first launch ran at 8 ms per step on the loaded
workstation, about 17 CPU minutes. The model and the reading rule are unchanged.)*

*Run 1 (stopped after the four Nosé–Hoover arms):* the O site still sat at the O atom, so the H pull gave each
molecule a net force of about 0.8·10³ kJ mol⁻¹ nm⁻¹ at the start. That put about 3.4 kJ/mol per molecule into the
centre-of-mass oscillation, which the nearly harmonic toy never shared with the rotations: T_com − T_on came out
+80 K at both time steps, not a time-step effect. Its T_on readings (§4) passed rules 1 and 2. The O site was then
balanced (test `test_the_start_geometry_is_a_stationary_point`) and all eight arms run again; `result.json` is run 2.

Arms: {Nosé–Hoover chain, CSVR} × {Δt = 2, 1 fs} × {`current` = O(½) B(½) A S F B(½) O(½) R as E2.5 §2,
`r-first` = … B(½) R O(½)}.

Measured per arm: T_on − T₀; the per-step residual T_on − (T₀ − K_n/(N_f k_B)) with K_n taken from R itself; ΔT_c/2
from the exact constraint forces of the stored state (every 10th step); T_com − T_on; and the drift of the conserved
quantity (K + U + bath for the chain, K + U − thermostat work for CSVR) as 2(dH/dt)/(N_f k_B).

**Reading, fixed before the run:**

1. `current`: the residual T_on − (T₀ − K_n/(N_f k_B)) lies within max(2 SE, 5 % of the predicted deficit) for all
   four arms, and the deficit at 1 fs is a quarter of that at 2 fs within the same allowance.
2. `r-first`: T_on − T₀ lies within max(2 SE, 0.2 K) for all four arms.
3. T_com − T_on of `current` and `r-first` agree within 2 combined SE at each Δt and thermostat.
4. The mechanism counts as **confirmed in the toy** if 1 and 2 hold. 3 and the drift are reported.

Tests (`test_nhc_rattle_order.py`, written with the script): SHAKE onto the constraints and momentum-free; R is the
mass-weighted projection (Pythagoras, idempotent); R's multiplier after a 10⁻⁶ ps step is the exact constraint force to
10⁻³; the chain's extended energy holds with `r-first`; CSVR's mean update is Bussi's.

    <python with NumPy ≥ 2 and pytest> -m pytest -p no:cacheprovider docs/research/nhc-rattle-order
    <python with NumPy> docs/research/nhc-rattle-order/nhc_rattle_order.py run docs/research/nhc-rattle-order/result.json

## 4. Result (run 2, `result.json`; 2026-12-27, NumPy 2.5.5, Python 3.13.5, about 5 CPU minutes)

T₀ = 298.15 K, 512 molecules, N_f = 3072; 1 ps discarded, 10 ps measured; ± one SE from 10 blocks. "Deficit" is the
prediction ⟨K_n⟩/(N_f k_B) from R itself; ΔT_c/2 comes independently from the exact constraint forces.

| thermostat | Δt | order | T_on − T₀ (K) | deficit (K) | ΔT_c/2 (K) | T_on − (T₀ − deficit) (K) | T_com − T_on (K) | drift (K/ns) |
|---|---|---|---|---|---|---|---|---|
| NHC | 2 fs | current | −11.80 ± 0.62 | 12.23 | 12.17 | +0.43 ± 0.63 | −2.72 ± 0.82 | −16.2 |
| NHC | 2 fs | r-first | +0.18 ± 0.75 | (12.34) | 12.28 | — | −4.48 ± 0.50 | +0.88 |
| NHC | 1 fs | current | −3.03 ± 0.71 | 3.07 | 3.06 | +0.03 ± 0.71 | −6.23 ± 0.43 | +3.29 |
| NHC | 1 fs | r-first | +0.18 ± 0.75 | (3.07) | 3.07 | — | −4.57 ± 0.53 | +0.28 |
| CSVR | 2 fs | current | −12.25 ± 0.68 | 12.22 | 12.16 | −0.03 ± 0.68 | −2.01 ± 0.63 | +4898 |
| CSVR | 2 fs | r-first | −0.48 ± 0.68 | (12.32) | 12.26 | — | −2.89 ± 0.48 | +0.80 |
| CSVR | 1 fs | current | −3.82 ± 0.76 | 3.06 | 3.06 | −0.76 ± 0.76 | −3.78 ± 0.97 | +280 |
| CSVR | 1 fs | r-first | −0.78 ± 0.77 | (3.07) | 3.06 | — | −4.25 ± 0.80 | +0.08 |

(In `r-first` the thermostat never reads the normal part. The bracketed value is what R removes before it reads.)

**Reading (rules of §3):**

1. **Holds.** All four `current` residuals lie within 2 SE. The deficit at 1 fs over that at 2 fs is 0.251 (Δt²: 0.25).
   The measured T₀ − T_on at 1 fs against a quarter of that at 2 fs: NHC 3.03 against 2.95, CSVR 3.82 against 3.06,
   both within 2 SE.
2. **Holds.** All four `r-first` arms lie within 2 SE of T₀. Pooled: −0.23 ± 0.37 K (−0.08 ± 0.12 %).
3. **Three of four.** T_com − T_on agrees between the orders at NHC 2 fs (1.8 SE), CSVR 2 fs (1.1) and CSVR 1 fs (0.4),
   but not at NHC 1 fs (2.4 SE). T_com − T_on is −2 to −6 K in every arm with no trend in Δt, so it shows the toy's
   incomplete equipartition between centre-of-mass and rotational modes (nearly harmonic, no collisions), not a time-step
   term. The toy cannot test this rule sharply.
4. **The mechanism is confirmed in the toy.** With the order of E2.5 §2 the displayed temperature is low by
   ⟨K_n⟩/(N_f k_B) = ΔT_c/2 for both thermostats, scaling as Δt². With R before the second O(½) it is at T₀.

**Also seen:**
- The deficit taken from R and ΔT_c/2 from the exact constraint forces agree to 0.5 % at 2 fs and 0.1 % at 1 fs. The
  study plan's exact-force formula (branch `claude/25-mester-nacl-target`, README §4.3, allowance 10 %) is therefore
  sound.
- **The conserved quantity:** with the old order CSVR's K + U − work drifts by +4898 K/ns at 2 fs and +280 K/ns at 1 fs,
  i.e. 0.08 N_f k_B T₀ over 10 ps at 2 fs. The thermostat books the scaling of the part that R then removes. With
  `r-first` the drift is ≤ 0.9 K/ns. The chain's K + U + bath drifts −16 K/ns at 2 fs with the old order, against
  +0.9 K/ns with `r-first`.
- **The reviewing session's 0.4–0.6 % leftover** (its single-seed toy of rigid dimers, R before the thermostat): not seen
  here. The pooled `r-first` offset is −0.08 ± 0.12 %. That session has since put it down to the scatter of one seed
  (four seeds: 0.9994 ± 0.0024 for CSVR).

**What the toy does not show:** the size in SPC/E. It shows the mechanism and the formula. The 17.55 K of the cancelled
run needs ΔT_c ≈ 35 K, the right order by the estimate in §2 but not measured.
