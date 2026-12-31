"""Arm L's run.toml with half the time step (README §9): python half_step_toml.py ARM_RUN_TOML OUT [--smoke]"""

import re
import sys
import tomllib
from pathlib import Path

src, out, smoke = Path(sys.argv[1]), Path(sys.argv[2]), "--smoke" in sys.argv
text = src.read_text()
system = (src.parent / tomllib.loads(text)["system"]).resolve()
# (old line, new line); every old line must occur exactly once
changes = [
    (r"^system = .*$", f'system = "{system}"'),
    (r"^timestep_fs = 1\.0$", "timestep_fs = 0.5"),
    (r"^steps = 20000000$", f"steps = {40 if smoke else 10_000_000}"),
    (r"^remove_com_every = 100$", "remove_com_every = 200"),
    (r"^every = 500$", f"every = {4 if smoke else 1000}"),  # thermo, 0.5 ps
    (r"^every = 4000$", f"every = {4 if smoke else 2000}"),  # trajectory, 1 ps
    (r"^every = 100000$", f"every = {20 if smoke else 100_000}"),  # checkpoint
]
for old, new in changes:
    text, n = re.subn(old, lambda _, new=new: new, text, flags=re.MULTILINE)
    if n != 1:
        sys.exit(f"{src}: {old} found {n} times")
out.write_text(text)
