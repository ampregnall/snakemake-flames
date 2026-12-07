#!/usr/bin/env python
"""Manage the pinned third-party tools (FLAMES, PoPS) listed in tools.yaml.

  python workflow/tools.py sync  [--force]          clone / check out every pinned commit
  python workflow/tools.py check                    verify checkouts match the pins (exit 1 if not)
  python workflow/tools.py pin NAME REF [--url URL] move NAME's pin to REF (branch/tag/SHA)

Also imported by the Snakefile to verify pins before a run.
"""

from __future__ import annotations

import argparse
import re
import subprocess
import sys
from pathlib import Path

import yaml

PROJECT_DIR = Path(__file__).resolve().parents[1]
PIN_FILE = PROJECT_DIR / "tools.yaml"


class ToolError(RuntimeError):
    pass


def git(path: Path | None, *args: str, check: bool = True) -> str:
    cmd = ["git"] + (["-C", str(path)] if path else []) + list(args)
    res = subprocess.run(cmd, capture_output=True, text=True)
    if check and res.returncode != 0:
        raise ToolError(f"`{' '.join(cmd)}` failed:\n{res.stderr.strip()}")
    return res.stdout.strip()


def load_pins(pin_file: Path = PIN_FILE) -> dict:
    pins = yaml.safe_load(pin_file.read_text()) or {}
    for name, p in pins.items():
        for key in ("url", "commit", "path"):
            if not p.get(key):
                raise ToolError(f"{pin_file}: {name} is missing `{key}`")
        if not re.fullmatch(r"[0-9a-f]{40}", str(p["commit"])):
            raise ToolError(f"{pin_file}: {name}.commit must be a full 40-character SHA")
        p["abspath"] = (PROJECT_DIR / p["path"]).resolve()
    return pins


def status(pin: dict) -> dict:
    path = pin["abspath"]
    if not (path / ".git").exists():
        return {"present": False, "head": None, "dirty": False, "matches": False}
    head = git(path, "rev-parse", "HEAD")
    dirty = bool(git(path, "status", "--porcelain", "--untracked-files=no"))
    return {"present": True, "head": head, "dirty": dirty, "matches": head == pin["commit"] and not dirty}


def describe(name: str, pin: dict, st: dict) -> str:
    if not st["present"]:
        return f"{name}: not cloned at {pin['path']}"
    bits = []
    if st["head"] != pin["commit"]:
        bits.append(f"checked out {st['head'][:12]} but pinned {pin['commit'][:12]}")
    if st["dirty"]:
        bits.append("has uncommitted local changes")
    return f"{name}: " + ("; ".join(bits) if bits else f"OK @ {pin['commit'][:12]}")


def _has_commit(path: Path, commit: str) -> bool:
    res = subprocess.run(["git", "-C", str(path), "cat-file", "-e", f"{commit}^{{commit}}"], capture_output=True)
    return res.returncode == 0


def _ensure_commit(path: Path, commit: str) -> None:
    if _has_commit(path, commit):
        return
    git(path, "fetch", "--quiet", "--tags", "origin")
    if not _has_commit(path, commit):
        git(path, "fetch", "--quiet", "origin", commit)  # not on any branch/tag (GitHub allows SHA fetch)


def sync_one(name: str, pin: dict, force: bool = False) -> None:
    path = pin["abspath"]
    if not (path / ".git").exists():
        path.parent.mkdir(parents=True, exist_ok=True)
        print(f"[{name}] cloning {pin['url']}")
        git(None, "clone", "--quiet", pin["url"], str(path))
    else:
        if git(path, "remote", "get-url", "origin") != pin["url"]:
            print(f"[{name}] setting origin -> {pin['url']}")
            git(path, "remote", "set-url", "origin", pin["url"])
        st = status(pin)
        if st["dirty"] and not force:
            raise ToolError(
                f"[{name}] {pin['path']} has uncommitted changes; commit/push or stash them, "
                "or re-run with --force to discard them."
            )
    _ensure_commit(path, pin["commit"])
    git(path, "checkout", "--quiet", "--detach", *(["--force"] if force else []), pin["commit"])
    print(f"[{name}] {pin['path']} @ {pin['commit'][:12]}")


def _rewrite_pin(name: str, commit: str, url: str | None) -> None:
    lines = PIN_FILE.read_text().splitlines(keepends=True)
    in_block, seen = False, False
    for i, line in enumerate(lines):
        if re.match(rf"^{re.escape(name)}:\s*$", line):
            in_block, seen = True, True
            continue
        if in_block and re.match(r"^\S", line):
            in_block = False
        if in_block:
            if re.match(r"^\s+commit:", line):
                lines[i] = re.sub(r"commit:.*", f"commit: {commit}", line)
            elif url and re.match(r"^\s+url:", line):
                lines[i] = re.sub(r"url:.*", f"url: {url}", line)
    if not seen:
        raise ToolError(f"{name} not found in {PIN_FILE}")
    PIN_FILE.write_text("".join(lines))


def pin(name: str, ref: str, url: str | None = None) -> None:
    pins = load_pins()
    if name not in pins:
        raise ToolError(f"Unknown tool {name!r}; known: {list(pins)}")
    p = pins[name]
    if url:
        p["url"] = url
    path = p["abspath"]
    if not (path / ".git").exists():
        git(None, "clone", "--quiet", p["url"], str(path))
    elif git(path, "remote", "get-url", "origin") != p["url"]:
        git(path, "remote", "set-url", "origin", p["url"])
    git(path, "fetch", "--quiet", "--tags", "--force", "origin")
    sha = None
    for candidate in (f"origin/{ref}", ref):
        out = subprocess.run(["git", "-C", str(path), "rev-parse", "--verify", "--quiet", f"{candidate}^{{commit}}"],
                             capture_output=True, text=True)
        if out.returncode == 0:
            sha = out.stdout.strip()
            break
    if sha is None:
        raise ToolError(f"[{name}] could not resolve {ref!r} in {p['url']} (pushed yet?)")
    old = p["commit"]
    _rewrite_pin(name, sha, url)
    p["commit"] = sha
    sync_one(name, p)
    print(f"[{name}] pin moved {old[:12]} -> {sha[:12]} ({ref}); commit tools.yaml to record it.")


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest="cmd", required=True)
    s = sub.add_parser("sync")
    s.add_argument("--force", action="store_true", help="discard local changes in the tool checkouts")
    sub.add_parser("check")
    p = sub.add_parser("pin")
    p.add_argument("name")
    p.add_argument("ref")
    p.add_argument("--url", default=None, help="switch the tool to this repository (e.g. your fork)")
    args = ap.parse_args()

    try:
        if args.cmd == "sync":
            for name, pin_ in load_pins().items():
                sync_one(name, pin_, force=args.force)
        elif args.cmd == "check":
            ok = True
            for name, pin_ in load_pins().items():
                st = status(pin_)
                print(describe(name, pin_, st))
                ok &= st["matches"]
            sys.exit(0 if ok else 1)
        elif args.cmd == "pin":
            pin(args.name, args.ref, args.url)
    except ToolError as e:
        sys.exit(f"ERROR: {e}")


if __name__ == "__main__":
    main()
