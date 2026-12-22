# 0023 — i-PI provider behaviour; degrees of freedom of a start state

- **Status:** accepted 2026-12-22. **Decided 2026-12-22 by Claude Opus 5.5 (`claude-opus-5-5`) under PyProgMo's
  delegation of 2026-12-21; open to overrule** (evidence in the last section). Proposed by the agent, 2026-11-29, for
  the author's review. The author asked for the repair and the fixes; the choices below were made while doing them.
  Built on ucmd-engine branch `theory-and-fixes`, merged into ucmd-engine `main` on 2026-12-04.
- **Context:** repairing the i-PI provider (spec/force-provider.md §5, ADR 0007) and the start
  state of constrained and `remove_angular` runs needed choices that neither the spec nor ADR 0007
  settles.
- **Decision:**
  1. **New provider key `virial`** (default `true`). `false` declares a client without stress: the
     run has no pressure and refuses a barostat.
  2. **An all-zero virial** from a periodic client with non-zero forces is an error. ASE sends
     zeros when it computed no stress, and a zero virial would give a wrong pressure silently
     (CLAUDE.md invariant 7).
  3. **Isolated systems:** the cell and its inverse go out as zeros; there is no virial.
  4. **Extra string:** a JSON object whose members are numbers or arrays of numbers, each an
     observable without a unit; anything else is an error. `energy_terms` and units, which spec §5
     mentions, are not defined yet.
  5. **`ipi-socket`**, the example name in spec/run-config.md, is accepted besides `i-pi`.
  6. **`remove_angular` is refused for atoms on one line** (two rotational degrees of freedom, not
     three). Before, nothing was removed there.
  7. **`remove_angular` with Langevin dynamics** takes no degrees of freedom from the run, as the
     noise brings the rotation back.
- **Consequences:**
  - No spec change. If the extra string is to carry units or energy terms, its format needs a
    spec entry first.
  - A client that sends other text in the extra string is refused (only ASE was tried).

## Acceptance of 2026-12-22

**Decided 2026-12-22 by Claude Opus 5.5 (`claude-opus-5-5`) under PyProgMo's delegation of 2026-12-21; open to
overrule.** Verdict: **accepted as written.**

- **All seven items are in ucmd-engine `main`.** The branch was merged on 2026-12-04 (`a468106`, STATUS.md of that day).
  - The registry takes `i-pi`, `ipi` and `ipi-socket` (`ucmd-cli/src/registry.rs`). `ipi` is a further alias that
    item 5 does not name.
  - An all-zero virial is refused, and `virial = false` is accepted (`ucmd-providers-ipi`).
  - `remove_angular` is refused for atoms on one line (`ucmd-md/src/velocities.rs`, with a test).
  - `remove_angular` takes no degrees of freedom under Langevin (`ucmd-cli/src/main.rs`).
- **Validated:** ucmd-engine `validation/ipi/REPORT.md`, PASS against ASE 3.29's `SocketClient`, with criteria fixed in
  `check.py` before the first run:
  - single points to ≤ 4·10⁻¹³;
  - socket runs agree with in-process runs (criterion 10⁻⁸; only a last printed digit differed);
  - a client without stress refused unless `virial = false`;
  - a killed client gives an error and an emergency checkpoint, as invariant 7 requires.

  [CAPABILITIES.md](../CAPABILITIES.md) lists the provider as validated.
- **Later decisions agree:**
  - Spec 0.2.0 added that the i-PI profile cannot serve Drude packages (spec/force-provider.md); this ADR does not
    touch that.
  - [ADR 0027](0027-ab-initio-first.md) Q27.8 rests the machine-learned-potential path on this provider.
- **Why accept now:** practice matches the text, the evidence was fixed before the run, and nothing is irreversible. No
  architecture invariant and no spec format changes.
- **Rejected: leave it proposed.** That would leave Q27.8's precondition and a provider listed as validated resting on
  an unreviewed record.
- **What would change it:** a second client (not ASE) that needs another extra-string format. That format needs a spec
  entry first, as the consequences say.
- **Not covered, unchanged:** units and `energy_terms` in the extra string. No study run uses the provider yet.

