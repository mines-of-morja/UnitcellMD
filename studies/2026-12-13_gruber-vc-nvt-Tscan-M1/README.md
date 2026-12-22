# 2026-12-13 Gruber electrolyte, transport over T (M1, NVT)

**Question.** How do transport, the Onsager and Stefan–Maxwell coefficients, and t₊ of the fixed-charge
control model M1 change from −20 to 45 °C? The 25 °C reference is `../2026-12-03_gruber-vc-nvt-25C`, which has
three seeds. This study is the transport half of the first temperature scan. The NPT half
(`../2026-12-12_gruber-vc-Tscan-M1`, `result/FINDINGS.md`) found ρ within 0.3 % but transport 3–6× too slow,
with an apparent activation energy of about 26 against 15–18 kJ/mol. These runs measure that with the proper
transport protocol and give the collective quantities that 1.5 ns NPT could not.

**System.** One package per temperature: the end of each 2 ns NPT run, scaled to the mean volume of its last
500 ps (`tools/study/package_from_run.py`). Seed s1 only: 12,975 atoms; 91 LiPF₆, so 1.03 M (see the campaign
draft).

**Protocol.** The ADR 0020 transport protocol, identical to the 25 °C study:
- velocity Verlet at 1 fs, global Nosé–Hoover chain with τ = 0.1 ps;
- thermostat target T_set = T₀ − (2/3)·ΔT_half, with ΔT_half measured at each T₀ from a 20 ps run with forces;
- 20 ns per run, frames every 1 ps. The queue's engine build ignores `velocities = true` (#117), so the production
  trajectories have no velocities; T_com comes from a separate 1 ns run per T (`chain/tcom_check.sh`), as at 25 °C.

`chain/stage2.sh` in the NPT study writes the packages, `temperatures.json` and `study.toml`, then submits
only the three diagonal runs (package × its own temperature).

**Analysis** (not yet queued; after the runs, as for 25 °C, with T₀ and never T_set):
- `ucmd-analyze transport` with formal and scaled charges;
- the T_com check (it must be T₀ within 2 SE or 0.5 K);
- `pool_stefan_maxwell.py` of the 25 °C study for Stefan–Maxwell coefficients;
- `analyze_structure.py` for pairing.

**Cost.** 3 × 20 ns, about 8 GPU hours each at ~60 ns/day, so about 25 h. It runs at priority 0, so any
other job goes first and these runs resume from checkpoints.
