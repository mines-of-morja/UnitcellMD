"""AI-0: where do the parameters of a system package come from?

    python3 tools/ffcheck/param_origin.py PACKAGE.ucsys [--json]

Reads the package's provenance (`forcefield_sources`, `transforms`). A package made by a script
from another one (`derived_from`) is followed back to the package the builder made. Each component
and energy term (charges, LJ, bonded) is classified with the origin table `param_origin.json`:
qm, experiment, mixed, transport-fitted, formal or open. A transform overrides the class of the
term it changes (a charge scale fitted to κ makes the charges transport-fitted).

The progress measure of the ab initio route (docs/research/ab-initio-direction.md) is the share of
component terms whose class is `qm`. Unknown sources are reported as `unknown`, never guessed.
Standard library only.
"""

from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[1]
TABLE = HERE / "param_origin.json"


def system_json(path: Path) -> Path:
    return path / "system.json" if path.is_dir() else path


def builder_provenance(
    path: Path, repo: Path = REPO, max_depth: int = 20
) -> tuple[dict, list[str]]:
    """The first provenance record with forcefield_sources along the derived_from chain, and the
    chain walked. derived_from is either a reference to another package (`package`, a path
    relative to the repository, as scripts write it) or the parent's provenance embedded whole
    (as `ucmd minimize` writes it)."""
    current = system_json(path)
    chain = [str(current)]
    prov = json.loads(current.read_text())["provenance"]
    for _ in range(max_depth):
        if prov.get("forcefield_sources"):
            return prov, chain
        parent = prov.get("derived_from")
        if parent is None:
            raise ValueError(f"no forcefield_sources and no derived_from; chain {chain}")
        if not isinstance(parent, dict):
            raise TypeError(f"derived_from is not an object; chain {chain}")
        if "package" in parent:
            nxt = system_json(repo / parent["package"])
            if not nxt.exists():
                raise FileNotFoundError(
                    f"derived_from {parent['package']} is missing; chain {chain}"
                )
            chain.append(str(nxt))
            prov = json.loads(nxt.read_text())["provenance"]
        else:
            chain.append("(embedded provenance)")
            prov = parent
    raise ValueError(f"derived_from chain longer than {max_depth}: {chain}")


def classify(prov: dict, table: dict) -> list[dict]:
    """One row per component and term: class, basis, citation, checked."""
    rows = []
    for fs in prov["forcefield_sources"]:
        comp, sid = fs["component"], fs.get("source_id", "")
        rule = next((r for r in table["sources"] if sid.startswith(r["match"])), None)
        for term in table["terms"]:
            if rule is None:
                entry = {"class": "unknown", "basis": f"no origin rule for {sid}", "citation": "",
                         "checked": False}  # fmt: skip
            elif rule.get(term) is None:
                continue  # the component has no such term (e.g. no bonded terms for an ion)
            else:
                entry = dict(rule[term])
            rows.append({"component": comp, "term": term, "source_id": sid,
                         "label": rule["label"] if rule else sid, **entry})  # fmt: skip
    for tr in prov.get("transforms") or []:
        rule = next(
            (
                r
                for r in table["transforms"]
                if r["kind"] == tr.get("kind")
                and tr.get("component") in r["components"]
                and abs(r["factor"] - tr.get("factor", float("nan"))) < 1e-12
            ),
            None,
        )
        target = [r for r in rows if r["component"] == tr.get("component")]
        term = rule["term"] if rule else "charges"
        for r in target:
            if r["term"] != term:
                continue
            if rule is None:
                r.update({"class": "unknown", "basis": f"unclassified transform {tr}",
                          "citation": "", "checked": False})  # fmt: skip
            else:
                r.update({k: rule[k] for k in ("class", "basis", "citation", "checked")})
                r["label"] = f"{r['label']} + {rule['label']}"
    return rows


def summary(rows: list[dict]) -> dict:
    counts: dict[str, int] = {}
    for r in rows:
        counts[r["class"]] = counts.get(r["class"], 0) + 1
    n = len(rows)
    return {"terms": n, "by_class": dict(sorted(counts.items())),
            "qm_share": round(counts.get("qm", 0) / n, 4) if n else 0.0,
            "unchecked": sum(1 for r in rows if not r["checked"])}  # fmt: skip


def markdown(rows: list[dict], summ: dict, chain: list[str]) -> str:
    out = ["| component | term | class | checked | basis | citation |", "|---|---|---|---|---|---|"]
    for r in rows:
        out.append(f"| {r['component']} | {r['term']} | {r['class']} | "
                   f"{'yes' if r['checked'] else 'no'} | {r['basis']} | {r['citation']} |")  # fmt: skip
    out += ["", (f"QM share: {summ['qm_share']:.0%} of {summ['terms']} component terms; "
            f"by class {summ['by_class']}; claims not yet checked: {summ['unchecked']}."),
            "", "Provenance chain: " + " → ".join(chain)]  # fmt: skip
    return "\n".join(out)


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("package", type=Path)
    ap.add_argument("--json", action="store_true", help="JSON instead of a Markdown table")
    ap.add_argument("--table", type=Path, default=TABLE)
    args = ap.parse_args()
    prov, chain = builder_provenance(args.package)
    rows = classify(prov, json.loads(args.table.read_text()))
    summ = summary(rows)
    if args.json:
        print(json.dumps({"chain": chain, "rows": rows, "summary": summ}, indent=1))
    else:
        print(markdown(rows, summ, chain))
    if any(r["class"] == "unknown" for r in rows):
        sys.exit(2)


if __name__ == "__main__":
    main()
