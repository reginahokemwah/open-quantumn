"""Build an offline HTML explorer. No external scripts, servers, or tracking."""
import json
from pathlib import Path


def build(data, target):
    curves = {}
    for r in data["trajectories"]:
        n, g = r["n"], r["rate"]
        key = f"{n}/{g:g}"
        curves.setdefault(key, []).append([
            r["tau"], r["log_negativity"], r["purity"], r["imbalance"],
            *[r[f"site_{i+1}"] for i in range(n)]
        ])
    text = Path(__file__).with_name("explorer.html").read_text(encoding="utf-8")
    payload = json.dumps(curves, allow_nan=False, separators=(",", ":"))
    Path(target).write_text(text.replace("/*CURVES*/null", payload), encoding="utf-8")
