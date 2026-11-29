# 0023 — i-PI provider behaviour; degrees of freedom of a start state

- **Status:** proposed by the agent, 2026-11-29, for the author's review. The author asked for the
  repair and the fixes; the choices below were made while doing them. Built on ucmd-engine branch
  `theory-and-fixes`.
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
