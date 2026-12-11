#!/usr/bin/env bash
# Move a study's folder to a Linux (ext4) disk and leave a symlink in its place.
#
#   tools/study/runs_on_ext4.sh [-n|--dry-run] [--allow-queued] [--dest DIR] STUDY
#
# STUDY is the study folder, e.g. studies/2026-12-12_my-study (in the checkout the queue uses).
# DIR defaults to $UCMD_RUNS_DIR or ~/ucmd-runs; the folder becomes DIR/<study name>.
#
# Why: on kernel 7.3 the new `ntfs` driver cannot read parts of large, fragmented files written
# line by line (thermo.tsv), so new run output goes to the Linux disk (docs/STATUS.md,
# 2026-12-11). The study driver follows the link, and paths in study.toml such as
# "../<other study>/packages/*.ucsys" still count from studies/<name>.
#
# The GPU container sees only the workspace and the run folder, so the GPU worker must mount
# the target:  UCMD_OPENMM_MOUNTS=/home/<you>/ucmd-runs  (the systemd unit sets it).
#
# Steps, and what it refuses:
#   1. refuses if a queue job of the study is claimed or running, or its driver.pid is alive;
#      refuses a queued (waiting) job too unless --allow-queued;
#   2. copies the folder to DIR/.<name>.partial (cp -a) and compares the copy with the original
#      byte by byte (diff -r); on any error the partial copy is removed and nothing else changes;
#   3. under the queue's spool lock (no worker can claim a job meanwhile) it checks 1. again and
#      that no file changed during the copy, then renames the original to
#      <repo>/.study-originals/<name>.ntfs-<date> (same disk: a rename, nothing is deleted),
#      the copy to DIR/<name>, and puts the symlink studies/<name> -> DIR/<name>.
# The original is kept; delete it yourself once the moved study has been checked.
#
# Git: files of the study that the checkout tracks (README.md, study.toml) now sit behind a
# symlink, so `git status` lists them as deleted and the link as untracked. They are unchanged
# in DIR/<name>. Do not commit that deletion.
set -euo pipefail

usage() { sed -n '2,7p' "$0" | sed 's/^# \{0,1\}//'; exit "${1:-2}"; }

dry=0
allow_queued=0
dest="${UCMD_RUNS_DIR:-$HOME/ucmd-runs}"
study=""
while [ $# -gt 0 ]; do
  case "$1" in
    -n|--dry-run) dry=1 ;;
    --allow-queued) allow_queued=1 ;;
    --dest) dest="${2:?--dest needs a folder}"; shift ;;
    -h|--help) usage 0 ;;
    -*) echo "unknown option $1" >&2; usage ;;
    *) [ -z "$study" ] || usage; study="$1" ;;
  esac
  shift
done
[ -n "$study" ] || usage

study="${study%/}"
name="$(basename "$study")"
studies="$(cd "$(dirname "$study")" && pwd)"
link="$studies/$name"
repo="$(dirname "$studies")"
spool="${UCMD_QUEUE_SPOOL:-$repo/queue}"
keep="$repo/.study-originals/$name.ntfs-$(date +%Y%m%d-%H%M%S)"

say() { echo "runs_on_ext4: $*"; }
die() { echo "runs_on_ext4: $*" >&2; exit 1; }

if [ -L "$link" ]; then
  say "$link is already a symlink to $(readlink "$link"); nothing to do"
  exit 0
fi
[ -d "$link" ] || die "no study folder $link"
[ -f "$link/study.toml" ] || [ -f "$link/README.md" ] || die "$link has neither study.toml nor README.md"
[ "$dry" = 1 ] || mkdir -p "$dest" || die "cannot create $dest"
dest="$(cd "$dest" 2>/dev/null && pwd || echo "$dest")"
target="$dest/$name"
partial="$dest/.$name.partial"
[ ! -e "$target" ] && [ ! -L "$target" ] || die "$target exists already; move or remove it first"
[ ! -e "$partial" ] || die "$partial exists (an interrupted earlier attempt?); remove it first"
case "$dest/" in "$link"/*) die "the destination lies inside the study" ;; esac

# 1. queue jobs and a living driver of this study. Prints a reason and exits 1 if busy.
busy() {
  python3 - "$spool" "$name" "$link" "$allow_queued" <<'EOF'
import json, os, sys
from pathlib import Path
spool, name, study, allow_queued = Path(sys.argv[1]), sys.argv[2], Path(sys.argv[3]), sys.argv[4] == "1"
reasons = []
for f in sorted((spool / "jobs").glob("*.json")):
    try:
        j = json.loads(f.read_text())
    except (OSError, ValueError):
        continue
    if j.get("study") != name:
        continue
    state = j.get("state")
    if state in ("claimed", "running"):
        reasons.append(f"job {j['id']} is {state} on {j.get('claimed_by')}")
    elif state == "queued" and not allow_queued:
        reasons.append(f"job {j['id']} is queued (--allow-queued moves it anyway; the worker "
                       "finds the study through the link)")
try:
    pid = int((study / "driver.pid").read_text().strip() or 0)
    cmd = Path(f"/proc/{pid}/cmdline").read_bytes().replace(b"\0", b" ").decode()
    if pid and "ucmd_study" in cmd:
        reasons.append(f"its study driver runs (pid {pid})")
except (OSError, ValueError):
    pass
for r in reasons:
    print(r)
sys.exit(1 if reasons else 0)
EOF
}

if ! why="$(busy)"; then
  die "refused, $name is busy: ${why//$'\n'/; }"
fi
[ -d "$spool/jobs" ] || say "note: no queue spool at $spool/jobs (UCMD_QUEUE_SPOOL); jobs not checked"

size_kb=$(du -sk "$link" | cut -f1)
existing="$dest"
while [ ! -d "$existing" ]; do existing="$(dirname "$existing")"; done
free_kb=$(df -Pk "$existing" | awk 'NR==2 {print $4}')
tracked=""
if git -C "$repo" rev-parse --git-dir > /dev/null 2>&1; then
  tracked=$(git -C "$repo" ls-files -- "studies/$name" 2>/dev/null | wc -l)
fi
say "study      $link ($((size_kb / 1024)) MiB)"
say "copy to    $target (free there: $((free_kb / 1024 / 1024)) GiB)"
say "original   kept as $keep"
[ "${tracked:-0}" -gt 0 ] && say "git        $tracked tracked file(s) will show as deleted in 'git status' (unchanged in the copy; do not commit that)"
(( free_kb > size_kb + size_kb / 10 + 1048576 )) || die "not enough free space in $dest"
if [ "$dry" = 1 ]; then
  say "dry run: nothing changed"
  exit 0
fi

# 2. copy and compare
marker="$(mktemp)"
trap 'rm -f "$marker"' EXIT
cleanup_partial() { rm -rf --one-file-system -- "$partial"; }
say "copying ..."
if ! cp -a -- "$link" "$partial"; then
  cleanup_partial
  die "copy failed (an unreadable file? see the cp error above); nothing changed, partial copy removed"
fi
say "comparing ..."
if ! diff -rq --no-dereference -- "$link" "$partial"; then
  cleanup_partial
  die "the copy differs from the original; nothing changed, partial copy removed"
fi

# 3. the swap, under the spool lock
mkdir -p "$spool" "$(dirname "$keep")"
exec 9>> "$spool/.lock"
flock 9
if ! why="$(busy)"; then
  cleanup_partial
  die "refused, $name became busy during the copy: ${why//$'\n'/; }; partial copy removed"
fi
changed="$(find "$link" -newer "$marker" -print -quit)"
if [ -n "$changed" ]; then
  cleanup_partial
  die "files changed during the copy (e.g. $changed); partial copy removed, try again"
fi
mv -T -- "$link" "$keep"
mv -T -- "$partial" "$target"
ln -s -- "$target" "$link"
flock -u 9
say "done: $link -> $target"
say "the GPU worker needs UCMD_OPENMM_MOUNTS=$dest"
