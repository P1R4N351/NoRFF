#!/usr/bin/env python3
# SPDX-License-Identifier: AGPL-3.0-or-later
"""Independent Python cross-check for NoRFF v1.1.0 closed-loop UL OLLA analyzer."""
from __future__ import annotations

import json
import pathlib
import subprocess
import sys


def run_cli(cli: str, rows: list[str]) -> dict:
    csv = "step,dbm,ms,temp,cfo,sc,a52,a54,rrc5,ulg,ulf,hist\n" + "\n".join(rows) + "\n"
    proc = subprocess.run([cli], input=csv, text=True, capture_output=True, check=True)
    return json.loads(proc.stdout)


def ols_slope(xs: list[float], ys: list[float]) -> float:
    mx = sum(xs) / len(xs)
    my = sum(ys) / len(ys)
    sxx = sum((x - mx) ** 2 for x in xs)
    sxy = sum((x - mx) * (y - my) for x, y in zip(xs, ys))
    return sxy / sxx


def main() -> int:
    cli = sys.argv[1] if len(sys.argv) > 1 else "./build/norff_olla_verify"
    # 1. Synthetic SNR_LIMITED
    snr_rows = [
        "9,-1.75,4000,48.0,10.0,1,1,1,1,20,10,2:10;4:10",
        "13,4.00,4000,48.2,12.0,1,1,1,1,20,12,6:10;8:10",
        "17,12.00,4000,48.5,14.0,1,1,1,1,20,14,12:10;14:10",
    ]
    r_snr = run_cli(cli, snr_rows)
    assert r_snr["regime"] == "SNR_LIMITED", f"expected SNR_LIMITED got {r_snr['regime']}"
    py_s = ols_slope([-1.75, 4.00, 12.00], [3.0, 7.0, 13.0])
    assert abs(r_snr["mcs_slope_per_db"] - py_s) < 1e-3, f"slope mismatch: {r_snr['mcs_slope_per_db']} vs {py_s}"

    # 2. Synthetic PA_COMPRESSION (peak at step 13, drops >= 1 MCS at step 17)
    pa_rows = [
        "9,-1.75,4000,48.0,10.0,1,1,1,1,20,10,6:10;8:10",
        "13,4.00,4000,48.2,12.0,1,1,1,1,20,12,12:10;14:10",
        "15,8.00,4000,48.4,13.0,1,1,1,1,20,12,10:10;12:10",
        "17,12.00,4000,48.5,14.0,1,1,1,1,20,12,4:10;6:10",
    ]
    r_pa = run_cli(cli, pa_rows)
    assert r_pa["regime"] == "PA_COMPRESSION" and r_pa["best_step"] == 13, f"unexpected PA: {r_pa}"

    # 3. Live Site B dataset if present
    live = pathlib.Path("data/norff_v1.1.0_watcher_olla.json")
    if live.exists():
        d = json.loads(live.read_text(encoding="utf-8"))
        rows = []
        for a in d["attempts"]:
            h = ";".join(f"{k}:{v}" for k, v in sorted((int(k), int(v)) for k, v in a["mcs_hist"].items()) if v > 0)
            rows.append(
                f"{a['tx_step']},{a['power_dbm']:.2f},{a['elapsed_ms']},{a['temp_c']:.2f},"
                f"{a['cfo_hz']:.1f},{int(a['setup_complete'])},{a['auth_0x52']},{a['auth_0x54']},"
                f"{a['rrc5']},{a['ul_grants']},{a['ul_fast']},{h or '0:0'}"
            )
        r_live = run_cli(cli, rows)
        xs = [s["dbm"] for s in r_live["steps"] if s["fresh"] > 0]
        ys = [s["mean_mcs"] for s in r_live["steps"] if s["fresh"] > 0]
        if len(xs) >= 3:
            ps = ols_slope(xs, ys)
            assert abs(r_live["mcs_slope_per_db"] - ps) < 1e-3, f"live slope mismatch: {r_live['mcs_slope_per_db']} vs {ps}"
        print(f"independent_olla_ref LIVE: regime={r_live['regime']} slope={r_live['mcs_slope_per_db']:.4f} best_step={r_live['best_step']}")

    print("independent_olla_ref PASS (SNR_LIMITED + PA_COMPRESSION verified)")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
