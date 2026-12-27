# Thermostat before RATTLE: the displayed temperature of constrained Nosé–Hoover and CSVR runs (2026-12-27)

- **Label:** exploration, evidence for the proposed amendment [E2.5 §7](../../design/E2.5.md). A toy port in NumPy,
  CPU only, about two minutes; no engine build or run, no queue job.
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
then about 0.9·10³ kJ mol⁻¹ nm⁻¹. In rigid water the constraint carries that force. So the size is right; this toy cannot
give the SPC/E number.

**Why V-3's arm X saw little.** C–H constraints carry no hydrogen-bond tension: angle and torsion forces on an H are
perpendicular to its bond, and the centripetal term is about 50 nm/ps² against roughly 10³ for water's H. My estimate
(*mine*) is ΔT_c/2 ≈ 0.1 K at 2 fs. Measured (`studies/2026-11-28_v3-thermo-consistency/result.json`): displayed
T − T₀ = −0.087 ± 0.042 K (`xh-nhc-2fs`) and −0.044 ± 0.037 K (`xh-nhc-1fs`), against +0.019 ± 0.031 K for the
unconstrained `nhc-tau0p1`. That is consistent with a deficit of about 0.1 K, and it cannot test the size.

## 3. The toy

`nhc_rattle_order.py` (model, port and reading in its docstring): 512 rigid water-shaped triatomics, each atom tied to its
own site by κ|Δ|²/2 + η|Δ|⁴/4 (κ = 3·10⁴ kJ mol⁻¹ nm⁻², η = 10⁷ kJ mol⁻¹ nm⁻⁴), the H sites 0.02 nm beyond the bond
ends. **Test values, no physical claim:** they give a mean constraint tension of about 700 kJ mol⁻¹ nm⁻¹ on each H and
librations near 900 cm⁻¹, the same order as liquid water. N_f = 6 per molecule. T₀ = 298.15 K, τ = 0.1 ps (chain of 3;
CSVR the same τ). 2 ps discarded, 20 ps measured, at 2 and 1 fs. Errors: SE from 10 contiguous blocks.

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
