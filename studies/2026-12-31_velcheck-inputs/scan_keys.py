"""Issue #117's class: keys of run.toml that the OpenMM bridge of the build that ran does not name in its source.

    python3 scan_keys.py ENGINE_REPO ROOT [ROOT ...] > keys.json
The build is the `ucmd 0.0.0 (hash)` of the run's log. A key counts as known if its name occurs as a string literal in the bridge's
Python files of that commit; a known name can still be unused (the barostat's `kind`; `velocities` under
[output.trajectory] before 2a4cc49, #117), so the list is a lower bound; scan_outputs.py asks the other way round.
"""

import collections
import json
import re
import subprocess
import sys
import tomllib

from scan_runs import label, walk

repo, roots = sys.argv[1], sys.argv[2:]
src = {}


def source(h):
    if h not in src:
        ls = subprocess.run(
            ["git", "-C", repo, "ls-tree", "-r", "--name-only", h, "bridge/src"],
            capture_output=True,
            check=True,
            text=True,
        ).stdout.split()
        src[h] = "".join(
            subprocess.run(
                ["git", "-C", repo, "show", f"{h}:{f}"],
                capture_output=True,
                text=True,
                check=False,
            ).stdout
            for f in ls
            if f.endswith(".py")
        )
    return src[h]


def keys(o, p=""):
    for k, v in o.items():
        yield p + k, v
        if isinstance(v, dict):
            yield from keys(v, p + k + ".")
        elif isinstance(v, list) and v and isinstance(v[0], dict):
            for x in v:
                yield from keys(x, p + k + ".")


res, builds, seen = collections.defaultdict(list), collections.Counter(), set()
for root in roots:
    for t in walk(root):
        if t.resolve() in seen:
            continue
        seen.add(t.resolve())
        log = "".join(
            p.read_text(errors="replace")
            for p in t.parent.glob("*.log")
            if p.stat().st_size < 5e6
        )
        m = re.search(r"ucmd 0\.0\.0 \(([0-9a-f]{7,})", log)
        if "openmm" not in log or not m:
            continue
        h = m.group(1)
        builds[h] += 1
        s = source(h)
        rel = label(t.parent)
        for k, v in keys(tomllib.loads(t.read_text())):
            last = k.split(".")[-1]
            if s and k != "title" and f'"{last}"' not in s and f"'{last}'" not in s:
                res[
                    f"{h} {k} = {v if not isinstance(v, (dict, list)) else '...'}"
                ].append(rel)
print(
    json.dumps(
        {
            "builds": builds,
            "no_source": [h for h in src if not src[h]],
            "keys_not_named_in_the_bridge": {
                k: {"n": len(v), "runs": sorted(v)[:40]} for k, v in sorted(res.items())
            },
        },
        indent=1,
    )
)
