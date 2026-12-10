#!/usr/bin/env python3
"""Regenerate demo_data.json and the data block of index.html.

The numbers on the live page come from the real command, never from hand-written
values: this script runs `rootfind` for each method, parses the printed iteration
log, and writes it out as JSON. Run it from the repository root:

    python3 tools/gen_demo.py --index index.html

Requires Go on PATH.
"""

from __future__ import annotations

import argparse
import json
import subprocess
import sys
from pathlib import Path

METHODS = ["bisection", "hybrid", "brent"]
PROBLEM = "cubic"
ARGS = ["-f", PROBLEM, "-a", "2", "-b", "3", "-tol", "1e-12", "-max", "100"]


def run_method(method: str) -> dict:
    cmd = ["go", "run", "./cmd/rootfind", *ARGS, "-method", method]
    out = subprocess.run(cmd, check=True, capture_output=True, text=True).stdout
    rows: list[dict] = []
    meta: dict[str, float] = {}
    for line in out.splitlines():
        parts = line.split()
        if not parts:
            continue
        if parts[0].lstrip("-").isdigit() and len(parts) == 4:
            n, x, fx, step = parts
            rows.append(
                {
                    "n": int(n),
                    "x": float(x),
                    "f": float(fx),
                    "step": float(step),
                }
            )
        elif parts[0] == "exact":
            meta["exact"] = float(parts[1])
        elif parts[0] == "error":
            meta["error"] = float(parts[1])
        elif parts[0] == "iterations":
            meta["iters"] = int(parts[1])
        elif parts[0] == "root":
            meta["root"] = float(parts[1])
    if not rows:
        raise SystemExit(f"no iteration rows parsed for method {method}")
    return {
        "method": method,
        "rows": rows,
        "iters": meta.get("iters", len(rows)),
        "error": meta.get("error", 0.0),
    }


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", default="demo_data.json", help="JSON output path")
    ap.add_argument("--index", default=None, help="index.html to rewrite in place")
    args = ap.parse_args()

    methods = [run_method(m) for m in METHODS]
    data = {
        "problem": "cubic x^3 - 2x - 5 on [2, 3]",
        "exact": 2.0945514815423265,
        "methods": methods,
    }
    text = json.dumps(data, indent=None, separators=(", ", ": "))
    Path(args.out).write_text(text + "\n")
    print(f"wrote {args.out}: {sum(len(m['rows']) for m in methods)} rows")

    if args.index:
        html = Path(args.index).read_text()
        start = html.index('<script id="data" type="application/json">')
        start = html.index(">", start) + 1
        end = html.index("</script>", start)
        Path(args.index).write_text(html[:start] + text + html[end:])
        print(f"rewrote data block in {args.index}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
