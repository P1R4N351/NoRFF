#!/usr/bin/env python3
# SPDX-License-Identifier: AGPL-3.0-or-later
"""Generate 4-panel publication-grade NoRFF v1.1.0 UL OLLA & PA-linearity figure (SVG + PNG)."""
from __future__ import annotations

import json
import pathlib
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np


def main() -> int:
    data_path = pathlib.Path(sys.argv[1] if len(sys.argv) > 1 else "data/norff_v1.1.0_watcher_olla.json")
    d = json.loads(data_path.read_text(encoding="utf-8"))
    fit = d["olla_report"]
    steps = sorted(fit["steps"], key=lambda s: s["dbm"])
    dbms = np.array([s["dbm"] for s in steps], dtype=float)
    labels = [f"g{s['step']}\n{s['dbm']:+.2f} dBm" for s in steps]
    atts = d["attempts"]

    plt.rcParams.update({
        "figure.facecolor": "#0b1120",
        "axes.facecolor": "#0f172a",
        "axes.edgecolor": "#334155",
        "axes.labelcolor": "#cbd5e1",
        "xtick.color": "#94a3b8",
        "ytick.color": "#94a3b8",
        "text.color": "#e2e8f0",
        "grid.color": "#334155",
    })
    fig, axes = plt.subplots(2, 2, figsize=(13.2, 8.6), dpi=160)
    fig.suptitle(f"NoRFF v1.1.0 — Commercial Macro-Cell UL OLLA & PA-Linearity Sweep (Regime: {fit['regime']})",
                 fontsize=12.6, fontweight="bold", color="#f8fafc", y=0.98)

    # Panel A: QPSK / 16-QAM / HARQ Retx composition
    axa = axes[0, 0]
    x = np.arange(len(steps))
    qpsk = np.array([s["qpsk_frac"] * (1.0 - s["retx_frac"]) * 100.0 for s in steps])
    qam16 = np.array([s["qam16_frac"] * (1.0 - s["retx_frac"]) * 100.0 for s in steps])
    retx = np.array([s["retx_frac"] * 100.0 for s in steps])
    axa.bar(x, qpsk, width=0.58, color="#38bdf8", label="QPSK (MCS 0–10)")
    axa.bar(x, qam16, width=0.58, bottom=qpsk, color="#34d399", label="16-QAM (MCS 11–20)")
    axa.bar(x, retx, width=0.58, bottom=qpsk + qam16, color="#f472b6", label="HARQ Retx (MCS 29–31)")
    axa.set_xticks(x, labels, fontsize=8.0)
    axa.set_ylabel("Share of UL DCI 0 grants (%)")
    axa.set_ylim(0, 108)
    axa.set_title("A. UL Modulation & HARQ Retransmission Mix", fontsize=10.2, fontweight="bold")
    axa.grid(True, axis="y", alpha=0.22)
    axa.legend(fontsize=7.6, loc="upper left", frameon=True, facecolor="#0f172a", edgecolor="#334155")

    # Panel B: Mean & peak fresh UL MCS vs nominal TX power
    axb = axes[0, 1]
    valid = [(s["dbm"], s["mean_mcs"], s["max_mcs"]) for s in steps if s["mean_mcs"] is not None]
    if valid:
        vx = np.array([v[0] for v in valid], dtype=float)
        vm = np.array([v[1] for v in valid], dtype=float)
        vk = np.array([v[2] for v in valid], dtype=float)
        axb.plot(vx, vm, marker="o", lw=2.2, color="#34d399", label="Mean fresh UL MCS (0–28)")
        axb.plot(vx, vk, marker="s", lw=1.4, ls="--", color="#fbbf24", label="Peak UL MCS")
        if len(vx) >= 3:
            mx, my = np.mean(vx), np.mean(vm)
            xs = np.linspace(float(vx.min()) - 0.5, float(vx.max()) + 0.5, 40)
            axb.plot(xs, my + fit["mcs_slope_per_db"] * (xs - mx), ls=":", lw=1.6, color="#f8fafc",
                     label=f"OLS: {fit['mcs_slope_per_db']:+.3f}±{fit['mcs_slope_se']:.3f} MCS/dB (t={fit['mcs_slope_t']:+.2f})")
    axb.set_xlabel("Nominal ESP32-S3 TX power (dBm)")
    axb.set_ylabel("UL MCS index")
    axb.set_title("B. Closed-Loop Macro eNB UL MCS vs TX Power", fontsize=10.2, fontweight="bold")
    axb.grid(True, alpha=0.22)
    axb.legend(fontsize=7.6, loc="best", frameon=True, facecolor="#0f172a", edgecolor="#334155")

    # Panel C: RRC SetupComplete, NAS Auth RT, UL Fast rate
    axc = axes[1, 0]
    w = 0.25
    sc = np.array([s["sc_rate"] * 100.0 for s in steps])
    au = np.array([s["auth_rt_rate"] * 100.0 for s in steps])
    uf = np.array([s["ul_fast_rate"] * 100.0 for s in steps])
    axc.bar(x - w, sc, width=w, color="#38bdf8", label="RRC SetupComplete")
    axc.bar(x, au, width=w, color="#a78bfa", label="NAS Auth RT (0x54+rrc5)")
    axc.bar(x + w, uf, width=w, color="#34d399", label="UL Fast Pre-Stage Hit")
    axc.set_xticks(x, labels, fontsize=8.0)
    axc.set_ylabel("Rate (%)")
    axc.set_ylim(0, 112)
    axc.set_title("C. Sign-In & Uplink Pre-Stage Efficiency vs TX Power", fontsize=10.2, fontweight="bold")
    axc.grid(True, axis="y", alpha=0.22)
    axc.legend(fontsize=7.6, loc="upper left", frameon=True, facecolor="#0f172a", edgecolor="#334155")

    # Panel D: Die temperature & residual CFO across attempt sequence
    axd = axes[1, 1]
    idx = np.arange(len(atts))
    temps = np.array([a["temp_c"] if a["temp_c"] is not None and a["temp_c"] > -40 else np.nan for a in atts], dtype=float)
    cfos = np.array([a["cfo_hz"] for a in atts], dtype=float)
    l1, = axd.plot(idx, temps, color="#fb923c", lw=1.9, marker="o", ms=3.5, label="On-die TSENS (°C)")
    axd.set_xlabel("Attempt index (g17 → g15 → g13 → g11 → g09)")
    axd.set_ylabel("ESP32-S3 die temperature (°C)", color="#fb923c")
    axd.tick_params(axis="y", labelcolor="#fb923c")
    axd2 = axd.twinx()
    l2, = axd2.plot(idx, cfos, color="#a78bfa", lw=1.4, alpha=0.88, marker="s", ms=3.0, label="Residual DL CRS CFO (Hz)")
    axd2.set_ylabel("Residual CFO (Hz)", color="#a78bfa")
    axd2.tick_params(axis="y", labelcolor="#a78bfa")
    axd.set_title("D. Die Temperature & CRS CFO Across Power Windows", fontsize=10.2, fontweight="bold")
    axd.grid(True, alpha=0.22)
    axd.legend(handles=[l1, l2], fontsize=7.6, loc="upper left", frameon=True, facecolor="#0f172a", edgecolor="#334155")

    plt.tight_layout(rect=[0, 0.02, 1, 0.94])
    fig.savefig("docs/fig_norff_olla.svg")
    fig.savefig("docs/fig_norff_olla.png")
    plt.close(fig)
    print("WROTE docs/fig_norff_olla.{svg,png}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
