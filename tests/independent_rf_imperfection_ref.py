#!/usr/bin/env python3
"""Independent Python/NumPy RF impairment & TX/RX de-embedding cross-validation
suite for NoRFF v1.0.0. Zero shared C synthesizer code."""

from __future__ import annotations

import json
import math
import subprocess
import sys
import tempfile
from pathlib import Path

import numpy as np

FS_30M = 30_720_000.0
FS_40M = 40_000_000.0
N_SPAN = 46_080

LLTF_SEQ = np.array([
    1, 1, -1, -1, 1, 1, -1, 1, -1, 1, 1, 1, 1, 1, 1, -1, -1, 1, 1, -1, 1, -1, 1, 1, 1, 1,
    0,
    1, -1, -1, 1, 1, -1, 1, -1, 1, -1, -1, -1, -1, -1, 1, 1, -1, -1, 1, -1, 1, -1, 1, 1, 1, 1,
], dtype=np.float64)


def gold_seq(c_init: int, n: int) -> np.ndarray:
    nc = 1600
    total = nc + n
    x1 = np.zeros(total, dtype=np.uint8)
    x2 = np.zeros(total, dtype=np.uint8)
    x1[0] = 1
    for i in range(31):
        x2[i] = (c_init >> i) & 1
    for i in range(total - 31):
        x1[i + 31] = x1[i + 3] ^ x1[i]
        x2[i + 31] = x2[i + 3] ^ x2[i + 2] ^ x2[i + 1] ^ x2[i]
    return x1[nc:] ^ x2[nc:]


def pack_iq10(iq: np.ndarray, path: Path) -> None:
    re = np.clip(np.rint(iq.real), -512, 511).astype(np.int32)
    im = np.clip(np.rint(iq.imag), -512, 511).astype(np.int32)
    words = (((re & 0x3FF) << 10) | (im & 0x3FF)).astype(np.uint32)
    words.tofile(path)


def lte_sym_start_30m(l: int) -> int:
    return (0 if l == 0 else 2208 + (l - 1) * 2192) if l < 7 else (15360 if l == 7 else 17568 + (l - 8) * 2192)


def lte_cp_30m(l: int) -> int:
    return 160 if l in (0, 7) else 144


def lte_crs_grid(pci: int, nprb: int, sf: int, l: int, port: int) -> tuple[np.ndarray, int]:
    ns = 2 * sf + l // 7
    ls = l % 7
    c_init = (1 << 10) * (7 * (ns + 1) + ls + 1) * (2 * pci + 1) + (2 * pci + 1)
    bits = gold_seq(c_init, 4 * 110)
    skip = 2 * (110 - nprb)
    b = bits[skip: skip + 4 * nprb]
    crs = ((1.0 - 2.0 * b[0::2]) + 1j * (1.0 - 2.0 * b[1::2])) / math.sqrt(2.0)
    if port == 0:
        v = 0 if ls == 0 else 3
    elif port == 1:
        v = 3 if ls == 0 else 0
    elif port == 2:
        v = 3 if (ns & 1) else 0
    else:
        v = 0 if (ns & 1) else 3
    return crs, (v + pci % 6) % 6


def apply_iq_imb(sig: np.ndarray, eps: complex) -> np.ndarray:
    return sig + eps * np.conj(sig)


def synth_lte_sf_40m_rff(
    pci: int, nprb: int, ports: int, sf: int, lead_40m: float, cfo_hz: float,
    lo_shift_sc: int, eps_tx: complex, eps_rx: complex, tx_lo_amp: float,
    rx_dc: complex, port_gains_db: list[float], port_delays_ns: list[float],
    port_phases_deg: list[float], aclr_asym: float, rng: np.random.Generator,
) -> np.ndarray:
    n_sc = 12 * nprb
    half = n_sc // 2
    sig_rf = np.zeros(N_SPAN, dtype=np.complex128)
    amp = 2.6
    # Build per-port 14-symbol TX baseband waveforms (at TX carrier f_c)
    t_all = np.arange(N_SPAN, dtype=np.float64) / FS_40M
    for p in range(ports):
        tx_p = np.zeros(N_SPAN, dtype=np.complex128)
        for l in range(14):
            g = np.zeros(n_sc, dtype=np.complex128)
            if p == 0 and l >= 2:
                # Random PDSCH QPSK strictly on non-CRS REs (TS 36.211 §6.10.1.2)
                g[:] = ((rng.integers(0, 2, n_sc) * 2 - 1) + 1j * (rng.integers(0, 2, n_sc) * 2 - 1)) * 0.25
                if l in (4, 7, 11):
                    for cp_i in range(min(ports, 2)):
                        _, csh = lte_crs_grid(pci, nprb, sf, l, cp_i)
                        g[csh::6] = 0.0
                elif ports == 4 and l == 8:
                    for cp_i in (2, 3):
                        _, csh = lte_crs_grid(pci, nprb, sf, l, cp_i)
                        g[csh::6] = 0.0
            if (p < 2 and l in (0, 4, 7, 11)) or (p >= 2 and l in (1, 8)):
                crs, sh = lte_crs_grid(pci, nprb, sf, l, p)
                for m in range(2 * nprb):
                    g[6 * m + sh] = crs[m]
            cp_s = lte_cp_30m(l) * (FS_40M / FS_30M)
            tu_s = 2048.0 * (FS_40M / FS_30M)
            t_cp0 = lead_40m + lte_sym_start_30m(l) * (FS_40M / FS_30M)
            t_use0 = t_cp0 + cp_s
            i0 = max(0, int(math.floor(t_cp0)))
            i1 = min(N_SPAN, int(math.ceil(t_use0 + tu_s)))
            if i1 <= i0:
                continue
            t = np.arange(i0, i1, dtype=np.float64)
            rel = (t - t_use0) / FS_40M
            # Use 2048-pt exact IFFT via direct tone sum on active tones
            nz = np.nonzero(g)[0]
            if len(nz) == 0:
                continue
            rf_k = np.where(nz < half, nz - half, nz - half + 1).astype(np.float64)
            # Fast vectorized eval via N=2048? Direct sum on sparse symbols or IFFT on dense symbols
            sym_fd = np.zeros(2048, dtype=np.complex128)
            bins = np.where(rf_k >= 0, rf_k.astype(np.int64), 2048 + rf_k.astype(np.int64))
            sym_fd[bins] = g[nz]
            # Exact time-domain evaluation using 2048-pt IFFT + linear interp on fractional rel*30.72M
            # For exact zero-distortion I/Q tests, evaluate IFFT at 2048*4? Use direct matrix for <=200 CRS, IFFT*exp for PDSCH
            if len(nz) <= 250:
                ph = 2.0 * np.pi * rf_k[:, None] * 15000.0 * rel[None, :]
                wave = np.sum(g[nz, None] * np.exp(1j * ph), axis=0)
            else:
                # 4x oversampled IFFT (8192) -> ~122.88 MS/s, tiny interp error
                fd4 = np.zeros(8192, dtype=np.complex128)
                b4 = np.where(rf_k >= 0, rf_k.astype(np.int64), 8192 + rf_k.astype(np.int64))
                fd4[b4] = g[nz]
                w4 = np.fft.ifft(fd4) * 8192.0
                idx_f = (rel * 4.0 * FS_30M) % 8192.0
                i_lo = np.floor(idx_f).astype(np.int64)
                frac = idx_f - i_lo
                wave = w4[i_lo] * (1.0 - frac) + w4[(i_lo + 1) & 8191] * frac
            tx_p[i0:i1] += amp * wave
        # Apply TX I/Q imbalance and TX LO leakage on Port 0 (reference RF chain)
        if p == 0:
            tx_p = apply_iq_imb(tx_p, eps_tx) + amp * tx_lo_amp * np.exp(1j * 0.35)
        # Apply per-port PA gain, phase, and cable delay skew
        gain_lin = 10.0 ** (port_gains_db[p] / 20.0)
        ph_rad = math.radians(port_phases_deg[p])
        d_samp = port_delays_ns[p] * 1e-9 * FS_40M
        # Fractional delay in frequency domain
        freqs = np.fft.fftfreq(N_SPAN, d=1.0 / FS_40M)
        tx_fd = np.fft.fft(tx_p) * gain_lin * np.exp(1j * ph_rad) * np.exp(-1j * 2.0 * np.pi * freqs * (d_samp / FS_40M))
        sig_rf += np.fft.ifft(tx_fd)

    # Inject asymmetric out-of-band PA regrowth shoulders above +9.5 MHz
    if aclr_asym > 0.0:
        hi_tone = aclr_asym * (rng.standard_normal(N_SPAN) + 1j * rng.standard_normal(N_SPAN))
        f = np.fft.fftfreq(N_SPAN, d=1.0 / FS_40M)
        mask = (f >= 9.6e6) & (f <= 13.4e6)
        hf = np.fft.fft(hi_tone)
        hf[~mask] = 0.0
        sig_rf += np.fft.ifft(hf)

    # Channel + RX LO shifted downconversion (LO = f_c + lo_shift_sc * 15 kHz)
    ch = np.exp(1j * 0.27)
    df_lo = lo_shift_sc * 15000.0
    rx_bb = ch * sig_rf * np.exp(1j * 2.0 * np.pi * (cfo_hz - df_lo) * t_all)
    # Apply RX I/Q imbalance, noise, and RX DC offset
    rx_bb = apply_iq_imb(rx_bb, eps_rx) + rx_dc
    rx_bb += 0.9 * (rng.standard_normal(N_SPAN) + 1j * rng.standard_normal(N_SPAN))
    return rx_bb


def synth_wifi_burst_40m(
    cfo_ppm: float, lo_leak_lin: float, tilt_db: float, rip_amp_db: float,
    pn_deg: float, guard_amp: float, lo_shift_hz: float, rng: np.random.Generator,
) -> np.ndarray:
    sig = np.zeros(4096, dtype=np.complex128)
    # L-STF (160 samples at 20 MS/s = 320 samples at 40 MS/s): periodic every 16 samples @20M
    stf_fd = np.zeros(64, dtype=np.complex128)
    for k in (-24, -20, -16, -12, -8, -4, 4, 8, 12, 16, 20, 24):
        stf_fd[k & 63] = (1.0 + 1j) * math.sqrt(13.0 / 6.0)
    stf_16 = np.fft.ifft(stf_fd)[:16] * 64.0
    stf_20 = np.tile(stf_16, 10)
    # L-LTF (32 CP + 64 + 64 = 160 samples @20M) with per-device tilt, ripple, and guard leakage
    ltf_fd = np.zeros(64, dtype=np.complex128)
    for k in range(-26, 27):
        if k == 0:
            continue
        mag = 10.0 ** ((tilt_db * (k / 52.0) + rip_amp_db * math.sin(0.55 * k)) / 20.0)
        ltf_fd[k & 63] = LLTF_SEQ[k + 26] * mag
    for k in (-31, -30, -29, -28, 28, 29, 30, 31):
        ltf_fd[k & 63] = guard_amp * (1.0 if (k & 1) else -1.0)
    ltf_sym = np.fft.ifft(ltf_fd) * 64.0
    ltf1 = ltf_sym.copy()
    ltf2 = ltf_sym * np.exp(1j * math.radians(pn_deg) * rng.standard_normal(64))
    ltf_20 = np.concatenate([ltf_sym[32:], ltf1, ltf2])
    burst_20 = np.concatenate([stf_20, ltf_20])
    # Add TX LO leakage directly at TX DC (null subcarrier k=0)
    burst_20 = burst_20 + lo_leak_lin * np.sqrt(np.mean(np.abs(ltf_sym) ** 2))
    # Upsample 2x to 40 MS/s
    start = 400
    t20 = np.arange(len(burst_20)) / 20e6
    cfo_hz = cfo_ppm * 2412.0
    b20_cfo = burst_20 * np.exp(1j * 2.0 * np.pi * (cfo_hz - lo_shift_hz) * t20)
    up = np.repeat(b20_cfo, 2)
    amp = 85.0 / (np.max(np.abs(up)) + 1e-6)
    sig[start: start + len(up)] = amp * up
    sig += 0.35 * (rng.standard_normal(len(sig)) + 1j * rng.standard_normal(len(sig)))
    return sig


def synth_lstf_only_40m(cfo_ppm: float, lo_shift_hz: float, rng: np.random.Generator) -> np.ndarray:
    sig = np.zeros(4096, dtype=np.complex128)
    stf_fd = np.zeros(64, dtype=np.complex128)
    for k in (-24, -20, -16, -12, -8, -4, 4, 8, 12, 16, 20, 24):
        stf_fd[k & 63] = (1.0 + 1j) * math.sqrt(13.0 / 6.0)
    stf_16 = np.fft.ifft(stf_fd)[:16] * 64.0
    stf_20 = np.tile(stf_16, 24)
    t20 = np.arange(len(stf_20)) / 20e6
    cfo_hz = cfo_ppm * 2412.0
    up = np.repeat(stf_20 * np.exp(1j * 2.0 * np.pi * (cfo_hz - lo_shift_hz) * t20), 2)
    amp = 85.0 / (np.max(np.abs(up)) + 1e-6)
    sig[400: 400 + len(up)] = amp * up
    sig += 0.35 * (rng.standard_normal(len(sig)) + 1j * rng.standard_normal(len(sig)))
    return sig


def run_cli(exe: str, args: list[str]) -> dict:
    res = subprocess.run([exe] + args, capture_output=True, text=True, check=True)
    return json.loads(res.stdout.strip())


def test_cfo_branches(exe: str, tdir: Path) -> None:
    for cfo in (-1250, -1050, -950, 950, 1050, 1250):
        rng = np.random.default_rng(492)
        files = []
        for sf in range(8):
            iq = synth_lte_sf_40m_rff(
                156, 100, 1, sf, 2000.0, cfo, 10, 0j, .14-.08j, 0.0,
                14-9j, [0.], [0.], [0.], 0., rng,
            )
            p = tdir / f"branch{sf}.bin"
            pack_iq10(iq, p)
            files.append(str(p))
        result = run_cli(exe, ["--lte", "2120000", "156", "100", "1", "0", "10", "2000"] + files)
        assert result["ok"] and result["n_sf"] == 8, (cfo, result)
        assert abs(result["cfo_hz"] - cfo) < 3.0, (cfo, result["cfo_hz"])
    print("PASS CFO branch checks with a stale 0 Hz starting estimate")


def main() -> int:
    exe = sys.argv[1] if len(sys.argv) > 1 else "./build/norff_verify"
    rng = np.random.default_rng(20261228)
    with tempfile.TemporaryDirectory() as td:
        tdir = Path(td)
        test_cfo_branches(exe, tdir)
        # TEST 1: NULL CONTROL A — terrible RX I/Q (-16 dB), IDEAL TX I/Q (0) -> must NOT leak into TX!
        eps_rx_bad = 0.14 - 0.08j  # |eps|=0.161 -> IRR=15.85 dB
        files_a = []
        for sf in range(8):
            iq = synth_lte_sf_40m_rff(
                156, 100, 1, sf, 2000.0, 250.0, 10, 0.0 + 0.0j, eps_rx_bad, 0.0,
                14.0 - 9.0j, [0.0], [0.0], [0.0], 0.0, rng,
            )
            p = tdir / f"t1_{sf}.bin"
            pack_iq10(iq, p)
            files_a.append(str(p))
        d1 = run_cli(exe, ["--lte", "2120000", "156", "100", "1", "250.0", "10", "2000.0"] + files_a)
        exp_rx_irr = -20.0 * math.log10(abs(eps_rx_bad))
        print(f"[TEST 1] bad_RX/ideal_TX: rx_irr={d1['rx_irr_db']:.2f}dB(exp {exp_rx_irr:.2f}) "
              f"tx_irr={d1['tx_irr_db']:.2f}dB(exp >34) tx_lo={d1['tx_lo_dbc']:.1f} ctrl={d1['tx_lo_ctrl_dbc']:.1f}")
        assert d1["deembedded"] and abs(d1["rx_irr_db"] - exp_rx_irr) <= 1.2, d1
        assert d1["tx_irr_db"] >= 34.0, d1

        # TEST 1b: bad_RX/ideal_TX with uncompensated +280 Hz CFO drift vs CLI cfo_hz=0.0
        files_a2 = []
        for sf in range(8):
            iq = synth_lte_sf_40m_rff(
                156, 100, 1, sf, 2000.0, 280.0, 10, 0.0 + 0.0j, eps_rx_bad, 0.0,
                14.0 - 9.0j, [0.0], [0.0], [0.0], 0.0, rng,
            )
            p = tdir / f"t1b_{len(files_a2)}.bin"
            pack_iq10(iq, p)
            files_a2.append(str(p))
        d1b = run_cli(exe, ["--lte", "2120000", "156", "100", "1", "0.0", "10", "2000.0"] + files_a2)
        print(f"[TEST 1b] +280Hz_drift(cli=0): cfo={d1b['cfo_hz']:+.1f}Hz rx_irr={d1b['rx_irr_db']:.2f}dB(exp {exp_rx_irr:.2f}) "
              f"tx_irr={d1b['tx_irr_db']:.2f}dB(exp >34)")
        assert d1b["deembedded"] and abs(d1b["rx_irr_db"] - exp_rx_irr) <= 1.2, d1b
        assert d1b["tx_irr_db"] >= 34.0, d1b
        assert abs(d1b["cfo_hz"] - 280.0) <= 25.0, d1b

        # TEST 1c: 2-port +6 dB Port-1 CRS-collision & jittered sym0 phi_rx regression (dk=-11)
        exp_rx_ph = -2.0 * eps_rx_bad.imag * 180.0 / math.pi  # +9.17 deg
        for tag, erx in (("1c-A_ideal_RX", 0.0 + 0.0j), ("1c-B_bad_RX", eps_rx_bad)):
            files_c1 = []
            for idx in range(8):
                sf = idx
                lead = 1200.0 + 300.0 * idx
                iq = synth_lte_sf_40m_rff(
                    156, 75, 2, sf, lead, 600.0, -11, 0.0 + 0.0j, erx, 0.0,
                    12.0 - 6.0j, [0.0, 6.0], [0.0, 0.0], [0.0, 0.0], 0.0, rng,
                )
                p = tdir / f"t1c_{tag}_{idx}.bin"
                pack_iq10(iq, p)
                files_c1.append(str(p))
            dc = run_cli(exe, ["--lte", "1937500", "156", "75", "2", "0.0", "-11", "2000.0"] + files_c1)
            print(f"[TEST {tag}] cfo={dc['cfo_hz']:+.1f}Hz rx_irr={dc['rx_irr_db']:.2f}dB "
                  f"rx_ph={dc['rx_phase_deg']:+.2f}deg tx_irr={dc['tx_irr_db']:.2f}dB")
            if erx == 0:
                assert dc["rx_irr_db"] >= 36.0 and dc["tx_irr_db"] >= 36.0, dc
            else:
                assert abs(dc["rx_irr_db"] - exp_rx_irr) <= 1.2, dc
                assert abs(dc["rx_phase_deg"] - exp_rx_ph) <= 2.5, dc
                assert dc["tx_irr_db"] >= 34.0, dc

        # TEST 2: NULL CONTROL B — IDEAL RX (0), terrible TX I/Q (-18 dB) + TX LO leakage (-12 dBc) at +10 and -10!
        eps_tx_bad = -0.10 + 0.07j  # |eps|=0.122 -> IRR=18.27 dB
        exp_tx_irr = -20.0 * math.log10(abs(eps_tx_bad))
        for dk in (10, -10):
            files_b = []
            for sf in range(8):
                iq = synth_lte_sf_40m_rff(
                    156, 100, 1, sf, 2000.0, -400.0, dk, eps_tx_bad, 0.0 + 0.0j, 0.25,
                    18.0 + 5.0j, [0.0], [0.0], [0.0], 0.0, rng,
                )
                p = tdir / f"t2_{dk}_{sf}.bin"
                pack_iq10(iq, p)
                files_b.append(str(p))
            d2 = run_cli(exe, ["--lte", "2120000", "156", "100", "1", "-400.0", str(dk), "2000.0"] + files_b)
            print(f"[TEST 2] dk={dk:+3d} ideal_RX/bad_TX: rx_irr={d2['rx_irr_db']:.2f}dB(exp >34) "
                  f"tx_irr={d2['tx_irr_db']:.2f}dB(exp {exp_tx_irr:.2f}) tx_lo={d2['tx_lo_dbc']:.1f}dBc ctrl={d2['tx_lo_ctrl_dbc']:.1f}dBc")
            assert d2["rx_irr_db"] >= 34.0, d2
            assert abs(d2["tx_irr_db"] - exp_tx_irr) <= 1.2, d2
            assert d2["tx_lo_dbc"] >= d2["tx_lo_ctrl_dbc"] + 25.0, d2

        # TEST 3: Joint RX+TX I/Q + 4-Port PA/Feeder Skew + Asymmetric ACLR
        gains = [0.0, -1.8, 1.2, -2.5]
        delays = [0.0, 24.0, -18.0, 42.0]
        phases = [0.0, 45.0, -70.0, 130.0]
        files_c = []
        for sf in range(8):
            iq = synth_lte_sf_40m_rff(
                415, 100, 4, sf, 2000.0, 120.0, 10, eps_tx_bad, eps_rx_bad, 0.20,
                -10.0 + 7.0j, gains, delays, phases, 2.2, rng,
            )
            p = tdir / f"t3_{sf}.bin"
            pack_iq10(iq, p)
            files_c.append(str(p))
        d3 = run_cli(exe, ["--lte", "2120000", "415", "100", "4", "120.0", "10", "2000.0"] + files_c)
        print(f"[TEST 3] joint_4p: rx_irr={d3['rx_irr_db']:.2f} tx_irr={d3['tx_irr_db']:.2f} "
              f"gain={d3['port_gain_db']} delay={d3['port_delay_ns']} aclr_asym={d3['aclr_asym_db']:+.2f}dB")
        assert abs(d3["rx_irr_db"] - exp_rx_irr) <= 1.5, d3
        assert abs(d3["tx_irr_db"] - exp_tx_irr) <= 1.8, d3
        for p in range(1, 4):
            assert abs(d3["port_gain_db"][p] - gains[p]) <= 0.4, (p, d3["port_gain_db"], gains)
            assert abs(d3["port_delay_ns"][p] - delays[p]) <= 2.5, (p, d3["port_delay_ns"], delays)
            assert d3["port_xcorr"][p] >= 0.90, d3["port_xcorr"]
        assert d3["aclr_asym_db"] >= 4.0, d3

        # TEST 4: Blind Zero-MAC Wi-Fi RFFI — 3 routers + cloned-CFO rogue (identical CFO=+12.0 ppm!)
        devs = [
            # (cfo_ppm, lo_leak, tilt_db, rip_db, pn_deg, guard_amp)
            (12.0, 0.30,  4.0, 0.2, 0.5, 0.02),  # AP A
            (12.0, 0.02, -6.5, 2.2, 6.0, 0.25),  # Rogue cloning AP A's CFO exactly!
            (-18.0, 0.12, 0.5, 0.4, 2.0, 0.08),  # AP B
        ]
        wfiles = []
        for idx, (cfo, lol, tilt, rip, pn, grd) in enumerate(devs):
            for k in range(6):
                iq = synth_wifi_burst_40m(cfo + rng.normal(0, 0.3), lol, tilt, rip, pn, grd, 312500.0, rng)
                pw = tdir / f"wf_{idx}_{k}.bin"
                pack_iq10(iq, pw)
                wfiles.append(str(pw))
        dw = run_cli(exe, ["--wifi", "1", "312500.0"] + wfiles)
        print(f"[TEST 4] wifi_rffi: frames={dw['frames']} clusters={dw['clusters']} "
              f"min_inter={dw['min_inter']:.2f} mean_intra={dw['mean_intra']:.2f} sep={dw['sep_ratio']:.2f}")
        assert dw["frames"] == 18 and dw["clusters"] == 3, dw
        assert dw["sep_ratio"] >= 4.0, dw

        # TEST 4b: 6 L-STF-only bursts must yield 0 false L-LTF frames
        sfiles = []
        for k in range(6):
            iq = synth_lstf_only_40m(rng.uniform(-20.0, 20.0), 312500.0, rng)
            ps = tdir / f"stf_{k}.bin"
            pack_iq10(iq, ps)
            sfiles.append(str(ps))
        ds = run_cli(exe, ["--wifi", "1", "312500.0"] + sfiles)
        print(f"[TEST 4b] lstf_only: frames={ds['frames']} clusters={ds['clusters']} (exp 0)")
        assert ds["frames"] == 0 and ds["clusters"] == 0, ds

    print("ALL NORFF INDEPENDENT RF IMPAIRMENT TESTS PASSED")
    return 0


if __name__ == "__main__":
    sys.exit(main())
