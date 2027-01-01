# NoRFF (`v1.1.0`)

Dual-variant, bare-`$5` ESP32-S3 **self-calibrating RX-de-embedded physical-layer RF transmitter fingerprinting (RFFI) & hardware impairment analyzer** — defaulting to **receive-only (`RX-only`)** (`no_tx.cmake` PASS) for **4G LTE (`40 MS/s`)** and **blind zero-MAC 2.4 GHz IEEE 802.11 Wi-Fi (`40 MS/s`)**, with an opt-in **SoftSIM-gated `RX/TX`** variant adding a pure C11 **closed-loop commercial macro-cell uplink OLLA & PA-linearity analyzer** (`src/norff_olla.c`, `src/softsim_gate.c`). Zero modem, zero external SDR hardware, zero PII.

- **Pure C11, NASA Power-of-Ten compliant:** `P10_CHECK bad=0`, `P10_FN_LEN_CHECK bad=0 while=0 alloc=0` (`<= 60` lines/fn, statically bounded loops, zero dynamic allocation in `src/`, zero global mutable state).
- **`0 B` `.data` / `0 B` `.bss` (host & Xtensa ESP32-S3):**
  - Host: `novsa_dsp.o = 19,436 B`, `novsa_sync.o = 24,179 B`, `norff_lte.o = 10,632 B`, `norff_wifi.o = 7,296 B`.
  - Xtensa: `norff_lte.c.obj = 13,005 B`, `norff_wifi.c.obj = 5,420 B`, `novsa_sync.c.obj = 14,544 B`.
  - Firmware binary: `norff_fw.bin = 268,688 B` (`0x41990`, `91%` free, `no_tx.cmake` PASS, SHA-256 `81b8ca28be2ef1936bf0993b14c8e1ed1356d349ac17d93e5fb6b55cfb45f5f6`).
- **Strict privacy invariant:** outputs only PHY-layer RF impairment metrics. Never decodes or prints Wi-Fi SIGNAL/MAC/BSSID/SSID/payload, and never stores LTE `PLMN`, `MCC/MNC`, `LAC`, `TAC`, `CellID`, `IMSI`, `TMSI`, or `C-RNTI`.

## How It Works

1. **Shifted-LO Self-De-Embedding (4G LTE `40 MS/s`):**
   - Tuning the receiver LO by `dk * 15 kHz` (`dk != 0`) spectrally separates the receiver's own I/Q image (`s_rx = -s + 2*dk`) from the base station transmitter's I/Q image (`s_tx = -s`) and places TX LO leakage off RX DC (`-dk`).
   - `norff_lte_pick_shift(pci, pref_dk)` avoids `dk ≡ (pci % 3) + 2 (mod 3)` so Port-0 CRS RX images never systematically collide with Port-1 CRS REs (plus a per-RE `rx_crs` exclusion mask guards the remaining same-side edge tones).
   - `refine_sf_cfo_05ms()` captures strictly `{SF 0, SF 5}` (avoiding MBSFN / TDD-UL subframes), enforces `sinr_sf >= 10 dB`, and refines per-subframe CFO across the exact `0.5 ms` `l=0 -> l=7` Port-0 CRS pair.
   - `acc_iq_imbalance()` derotates the RX image using the FFT-window midpoint `sym_t_s = (sym0 + sym_start_30m(l)*step + 1024*step) / 40e6`, keeping phase error `< 1°` even under `±600 Hz` CFO and jittered subframe offsets.
   - Extracts self-de-embedded RX & TX I/Q imbalance (IRR, gain dB, phase deg), TX LO leakage vs empty-guard control, 2/4-port PA/feeder gain & group-delay skew (`port_xcorr` via delay-invariant adjacent-pilot slope coherence), and `40 MS/s` out-of-band ACLR asymmetry.
2. **Blind Zero-MAC Wi-Fi RFFI (`40 MS/s`, 2.4 GHz):**
   - Twin-64 `L-LTF` correlator with `L-STF` false-trigger rejection: `(p_non4/40) >= 0.35*(p_4/12)`, `g_lltf_seq`-equalized adjacent-subcarrier coherence `coh >= 0.55`, and RMS phase noise `pn_deg <= 25.0°`.
   - Clusters 7-feature hardware vectors (`cfo_ppm`, `lo_leak_dbc`, `iq_mirror_db`, `ltf_tilt_db`, `ltf_ripple_db`, `phase_noise_deg`, `guard_aclr_dbc`) in a deterministic batch using fixed feature scales and Welford variance.

## v1.0.1 report format

LTE uses cyclic-prefix phase to qualify the 2 kHz ambiguity in the 0.5 ms CRS carrier estimate. A subframe with an ambiguous estimate is excluded from the LTE accumulation. Wi-Fi groups sorted sets of finite features, so reordering the same accepted frames gives the same grouping. The 900-frame batch covers the firmware capture budget. Capacity and nonfinite drops are reported. Clusters describe feature similarity. Unsupported and nonfinite estimates are JSON `null`.

The published v1.0.0 captures below use the older report format. See the v1.0.1 release for new verification results.

## Live Bare `M5StickS3` Proof (`data/norff_v1.0.0_live.json`)

Captured on a bare `M5StickS3` PCB antenna (`no_tx.cmake` PASS, `0` crashes, `8 MiB` flash restored byte-for-byte after run, `pll=0` on all 10 LTE runs, `80/80` subframes accepted):

### 1. Shifted-LO 4G LTE (4 live bands, 10 runs, `SINR = 14.77..20.89 dB`)

| Carrier (kHz) | Band / Config | `dk` | `SINR` (dB) | `CFO` (Hz) | `RX IRR` (dB) | `TX IRR` (dB) | Port Gain (dB) | Port Delay (ns) | `ACLR` asym (dB) |
|---|---|---:|---:|---:|---:|---:|---|---|---:|
| `1937500` | B2 FDD `75p` `2tx` | `+10` | `16.77` | `+107.8` | `38.95` | `38.25` | `[0.0, 5.65]` | `[0.0, -2.29]` | `+7.23` |
| `1937500` | B2 FDD `75p` `2tx` | `-11` | `18.15` | `+508.8` | `35.70` | `39.36` | `[0.0, 5.92]` | `[0.0, -2.05]` | `+7.56` |
| `2120000` | B4 FDD `100p` `4tx` | `+10` | `17.29` | `-414.9` | `55.95` | `37.09` | `[0.0, 4.37, -6.70, -0.18]` | `[0.0, 4.91, 4.98, 11.95]` | `+10.37` |
| `2120000` | B4 FDD `100p` `4tx` | `-11` | `15.03` | `-203.2` | `38.06` | `35.01` | `[0.0, 4.42, -6.16, 0.06]` | `[0.0, 4.63, 3.70, 7.64]` | `+5.41` |
| `2605000` | B41/38 TDD `100p` `4tx` | `+10`* | `18.91` | `+76.1` | `38.69` | `35.84` | `[0.0, 1.93, -1.03, 2.55]` | `[0.0, -3.73, -5.62, -5.55]` | `-0.57` |
| `2605000` | B41/38 TDD `100p` `4tx` | `-11` | `14.77` | `+20.1` | `31.30` | `44.55` | `[0.0, 1.88, -0.92, 2.57]` | `[0.0, -3.80, -3.66, -7.04]` | `-0.30` |
| `2650000` | B7 FDD `100p` `4tx` | `-11` | `20.89` | `+310.3` | `36.85` | `57.50` | `[0.0, 0.58, -6.58, -11.17]` | `[0.0, 2.24, 4.62, 9.63]` | `-2.38` |
| `2650000` | B7 FDD `100p` `4tx` | `+10` | `15.63` | `+461.8` | `49.93` | `52.05` | `[0.0, 0.62, -6.48, -11.24]` | `[0.0, 3.01, -0.59, 24.57]` | `-1.40` |
| `2650000` | B7 FDD `100p` `4tx` | `-20` | `19.26` | `+505.6` | `43.62` | `39.18` | `[0.0, 0.59, -6.54, -11.21]` | `[0.0, 2.74, -0.06, -1.87]` | `-2.21` |
| `2650000` | B7 FDD `100p` `4tx` | `+21` | `16.07` | `+332.8` | `49.98` | `43.88` | `[0.0, 0.69, -6.71, -11.21]` | `[0.0, 3.30, 1.13, 9.41]` | `-1.73` |

`*` First attempt on `2605000 dk=+10` experienced a transient wideband noise-floor drop (`7.04 dB`); the bounded 1-shot retune retry (`LTE_RETRY`) recovered immediately to `18.91 dB`.

Key live findings:
- **CRS-collision fix verified live:** On `1937.5 MHz` (`PCI=156`, `pci%3=0`), earlier `dk=-10` runs suffered repeatable Port-1 CRS image leakage (`RX IRR = 18.8–21.3 dB`, `rx_phase = +9.4..+9.9°`). Switching to `dk=-11` via `norff_lte_pick_shift()` restored `RX IRR = 35.70 dB` (`rx_phase = -0.56°`).
- **4-shift LO invariance (`2650.0 MHz`):** Relative PA/feeder gains held within `0.11–0.23 dB` across all four distinct shifts (`-11, +10, -20, +21`). Candid caveat: the weakest port (`port 3`, `-11.2 dB` below Port 0) showed higher group-delay variance (`-1.87..+24.57 ns`) than Ports 1–2 (`2.24..3.30 ns`, `-0.59..+4.62 ns`).
- **Candid note on `tx_lo_ctrl_dbc`:** Elevated control-bin power on `2650.0 dk=+21` (`-19.14 dBc`) and `dk=+10` (`-24.60 dBc`) reflects adjacent-channel energy near the upper guard band rather than TX LO leakage.

### 2. Blind Zero-MAC 2.4 GHz Wi-Fi RFFI

- **Channel 1:** `19` valid `L-LTF` frames grouped into `7` clusters (`min_inter = 2.87`, `mean_intra = 0.49`, `sep_ratio = 5.90`, `pn_deg = 4.32..14.32° <= 25.0°`, `snr_db = 19.4..29.4 dB`).
- **Channels 6 & 11 (candid null):** `0` frames captured within the `150`-capture window on this run.

## Independent Host/ASan Cross-Validation (`tests/independent_rf_imperfection_ref.py`)

Verified with a standalone Python/NumPy synthesizer (zero shared C DSP code) under both `-O2 -Wall -Wextra -Werror -Wconversion` and `-fsanitize=address,undefined`:

- `TEST 1` (`bad_RX` `-15.85 dB` / ideal TX): `rx_irr = 15.21 dB`, `tx_irr = 53.39 dB`, `tx_lo = -39.6 dBc` vs ctrl `-53.0 dBc`.
- `TEST 1b` (`+280 Hz` uncompensated drift, CLI `cfo_hz=0`): recovered `cfo = +279.9 Hz`, `rx_irr = 14.97 dB`, `tx_irr = 55.79 dB`.
- `TEST 1c-A` (`2-port +6 dB`, `dk=-11`, `+600 Hz`, jittered `lead_40m`, ideal RX): `cfo = +600.0 Hz`, `rx_irr = 40.37 dB`, `rx_ph = +1.10°`, `tx_irr = 50.80 dB`.
- `TEST 1c-B` (`2-port +6 dB`, `dk=-11`, `+600 Hz`, jittered `lead_40m`, `bad_RX` `exp IRR=15.85 dB`, `ph=+9.17°`): `cfo = +600.4 Hz`, `rx_irr = 15.49 dB`, `rx_ph = +9.94°`, `tx_irr = 45.03 dB`.
- `TEST 2` (`ideal_RX` / `bad_TX` `-18.27 dB` + TX LO `-12 dBc`): `dk=+10` `rx_irr=50.95`, `tx_irr=18.48`, `tx_lo=-12.0` vs ctrl `-54.3`; `dk=-10` `rx_irr=52.53`, `tx_irr=18.24`, `tx_lo=-11.9` vs ctrl `-49.1`.
- `TEST 3` (`joint 4-port` + asymmetric ACLR): `rx_irr = 14.98`, `tx_irr = 18.41`, `gain = [0.0, -1.66, 1.22, -2.47]` (true `[0.0, -1.80, 1.20, -2.50]`), `delay = [0.0, 23.76, -18.02, 42.03] ns` (true `[0.0, 24.0, -18.0, 42.0]`), `aclr_asym = +5.72 dB`.
- `TEST 4` (`wifi_rffi`, 3 transmitters incl. cloned-CFO rogue): `18/18` frames, `3` exact clusters, `min_inter = 11.34`, `mean_intra = 0.59`, `sep_ratio = 19.20`.
- `TEST 4b` (`6` `L-STF`-only bursts): `0` false frames, `0` clusters.

## Build & Verify

```sh
make test
make asan
cd firmware && . $IDF_PATH/export.sh && idf.py build
```

## License

AGPL-3.0-or-later (see [LICENSE](LICENSE)). The bundled `esp_sdr` component inherits GPL-3.0-or-later from ESPARGOS `esp-sdr`.

---

## v1.0.2 — SenseCAP Watcher `ota_2` Trial-Slot Port (Indoor Lab)

Added dual-board `SDR_BOARD=sensecap-watcher` support (`watcher_trial.{h,c}`, `watcher_trial_model.h`, `partitions_sensecap_watcher_ota2.csv`, `sdkconfig.sensecap-watcher`) with fail-closed `ota_2` auto-return (`PIRANESI_TRIAL_SLOT_AUTO_RETURN_V2`), zero `nvs_flash_erase`, and PSRAM JSON archiving (`32,768 B` buffer). Build with:

```sh
cd firmware && idf.py -B build-watcher -DSDR_BOARD=sensecap-watcher set-target esp32s3 build
```

Live indoor lab (USB-cabled SenseCAP Watcher) capture via `watcher-vui 2.11.29` (`seq=56`, `cb_tripped=false`, auto-returned to `ota_1`, archived at `data/norff_v1.0.2_watcher_zlab.json`, `10,280 B` on SD, SHA-256 `0038e2aab7255f319ee7dff9f5a82b0d45df91ecd3b39e0775825ddccb8a93ad`):

- **10/10 LTE runs (`PCI 156`):** `1937.5 MHz` (`dk=+10/-11`, `8/8` SF each, `RX IRR 30.74–36.21 dB`), `2120.0 MHz` (`dk=+10/-11`, `6/8` & `5/8`, `RX IRR 31.60–36.49 dB`), `2605.0 MHz` TDD (`dk=+10/-11`, `8/8` each, `SINR 18.46–19.01 dB`, `TX IRR 36.50–53.74 dB`), and `2650.0 MHz` 4-shift sweep (`dk=-11/+10/-20/+21`, `3–6/8` SF, `RX IRR 25.22–29.03 dB`, `ACLR asym -1.72..+1.15 dB`).
- **3/3 blind zero-MAC Wi-Fi channels:** `ch=1` (`9` frames, `8` clusters, `min_inter=3.11`, `mean_intra=0.14`, `sep_ratio=22.55`), `ch=6` (`0` frames, clean `null` metrics), `ch=11` (`4` frames, `3` clusters, `min_inter=5.70`, `mean_intra=0.70`, `sep_ratio=8.09`).

`norff-watcher-ota2-v1.0.2.bin`: `413,024 B`, SHA-256 `7f21c668f24df69c133d94bf7b53fc4c224bea4f63be37a9b625e68d75dac95f`, `no_tx.cmake` PASS.

---

## v1.1.0 — Dual-Variant Architecture & Live Commercial Macro-Cell UL OLLA Sweep

### Dual-Variant Design (`RX-only` default + opt-in SoftSIM-gated `RX/TX`)

- **Default `RX-only` variant:** compiles with `no_tx.cmake` enforced (zero TX symbols), preserving full `v1.0.0`/`v1.0.1`/`v1.0.2` self-de-embedded LTE & zero-MAC Wi-Fi RFFI behavior.
- **Opt-in `RX/TX` variant (`-DNORFF_ENABLE_TX=1` + `firmware/sdkconfig.tx`):** adds runtime fail-closed SoftSIM TLV gating (`src/softsim_gate.c`, returning `-EACCES` on missing/invalid/oversized/malformed profiles; `tests/test_tx_variant.c` `7/7` PASS) alongside the pure C11 NASA Power-of-Ten uplink OLLA & PA-linearity analyzer (`src/norff_olla.c`, `tools/norff_olla_verify.c`).
- **P10 & static memory (`make clean && make test && make asan`):** `P10_FN_LEN_CHECK bad=0 while=0 alloc=0`; `0 B` `__DATA` across all 6 object files (`novsa_dsp.o`, `novsa_sync.o`, `norff_lte.o`, `norff_wifi.o`, `norff_olla.o`, `softsim_gate.o`); `independent_rf_imperfection_ref.py`, `independent_olla_ref.py` (synthetic + live `seq=98`), `json_contract`, and `test_tx_variant` (`7/7`) all PASS under both `-O2` and ASan/UBSan.

#### SenseCAP Watcher ESP32-S3 Firmware Builds (`IDF v6.1.1`)

| Variant | Build Path | Size (B) | SHA-256 | TX Gate |
|---|---|---:|---|---|
| `RX-only` (default) | `firmware/build_rx_watcher/norff_fw.bin` | `413,040` | `5b9d64d14fc77a2698776ecf40783cc328e3cc6d4085c3c7074816089ce2961e` | `no_tx.cmake` PASS |
| `RX/TX` (opt-in) | `firmware/build_rxtx_watcher/norff_fw.bin` | `413,248` | `450d50062234d2c94aa46ce9e8e23996acdacdcf312a3cde25a60833b96839be` | `softsim_gate` fail-closed |

```sh
# RX-only default
cd firmware && idf.py -B build_rx_watcher -DSDR_BOARD=sensecap-watcher set-target esp32s3 build

# Opt-in SoftSIM-gated RX/TX variant
cd firmware && idf.py -B build_rxtx_watcher -DSDR_BOARD=sensecap-watcher -DNORFF_ENABLE_TX=1 -DSDKCONFIG_DEFAULTS="sdkconfig.defaults;sdkconfig.sensecap-watcher;sdkconfig.tx" set-target esp32s3 build
```

### Live Site B 5-Power Closed-Loop UL OLLA & 3GPP Link-Budget Staircase (`data/norff_v1.1.0_watcher_olla.json`)

Captured losslessly on Z-Lab `SenseCAP Watcher` (`seq=98`, `1937.5 MHz`, `PCI 156`, `75 PRB`, `rx_gain=56`, `ul_off=-3 us`, `xtal_ppb=-2460`, bare PCB antenna) via RAM-to-SD per-attempt serialization (`57/57` attempts, `13,935 B` JSON, zero UART loss or truncation; `watcher_returned=true`, `cb_tripped=false`). The `g17` window exited early at `18.98 s` (`4` attempts) on Auth Reject (`reason=11`), while `g15..g09` ran their full ~`36–39 s` windows.

| Step | Power (dBm) | `NoEcho v1.1.0` PRACH Hits | Attempts (`n`) | `SetupComplete` | `0x52` / `0x54` / `rrc5` | `DCI 0` (`fresh`/`retx`) | `QPSK` / `16-QAM` / `Retx` | Mean / Max MCS | 1-PRB TBS (bits) | UL Fast Rate | Die Temp (°C) | CFO Span (Hz) |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `17` | `+12.00` | `8/8` | `4` | `3/4` (`75.0%`) | `3 / 3 / 2` | `290` (`261 / 29`) | `55.2% / 44.8% / 10.0%` | `8.55 / 20` | `133.5` | `51.4%` (`75/146`) | `45.94 → 49.88` | `1212` |
| `15` | `+8.00` | `8/8` | `8` | `5/8` (`62.5%`) | `1 / 0 / 0` | `419` (`361 / 58`) | `89.2% / 10.8% / 13.8%` | `4.39 / 20` | `83.2` | `49.1%` (`109/222`) | `50.32 → 50.32` | `308` |
| `13` | `+4.00` | `8/8` | `11` | `2/11` (`18.2%`) | `0 / 0 / 0` | `157` (`139 / 18`) | `87.1% / 13.0% / 11.5%` | `3.73 / 16` | `67.6` | `58.6%` (`58/99`) | `50.32 → 51.64` | `749` |
| `11` | `+1.50` | `7/8` | `17` | `0/17` (`0.0%`) | `0 / 0 / 0` | `0` (`0 / 0`) | `—` | `—` | `—` | `—` | `51.64 → 50.76` | `854` |
| `9` | `-1.75` | `7/8` | `17` | `0/17` (`0.0%`) | `0 / 0 / 0` | `0` (`0 / 0`) | `—` | `—` | `—` | `—` | `51.20 → 51.20` | `1896` |

*Notes:* `DCI 0` counts every non-CQI uplink grant observed in `ul_mcs_hist[0..31]`, whereas `UL Fast Rate` divides pre-staged fast transmissions (`ul_fast`) by fired PUSCH attempts (`ul_grants`). `0x52` / `0x54` / `rrc5` count attempts observing NAS Authentication Request (`0x52`), Authentication Reject (`0x54`), and RRC Connection Release (`rrc=5`). In `lte_netif` summaries, `g17` and `g15` reached stage `6` (`AUTH`), `g13` reached stage `5` (`SETUP`), and `g11`/`g09` stopped at stage `4` (`MSG3`/no Msg4).

![NoRFF v1.1.0 UL OLLA & PA-Linearity Sweep](docs/fig_norff_olla.png)

#### Candid Statistical & Link-Budget Assessment

- **Analyzer classification:** `norff_olla_verify` classifies the sweep as **`SNR_LIMITED`** with `best_step = 17` (`+12.00 dBm`, `best_mean_mcs = 8.55`), `mcs_slope_per_db = +0.6031 ± 0.2528 MCS/dB` (`t = +2.386`), `qam16_slope_per_db = +0.0398 /dB`, and `retx_slope_per_db = -0.0018 /dB`.
- **Small-sample caveat:** only **3** steps (`g13`, `g15`, `g17`) sustained `SetupComplete` and received non-CQI UL DCI 0 grants, leaving **`df = 1`** for the OLS fit (`t_0.975,1 = 12.706`; observed `t = +2.386` corresponds to two-sided `p ≈ 0.25`). The monotonic climb in `SetupComplete` (`0% → 0% → 18.2% → 62.5% → 75.0%`), `mean_mcs` (`3.73 → 4.39 → 8.55`), and `16-QAM` share at `g17` (`44.8%`) is consistent with SNR-limited operation and shows **no evidence of PA compression** at step `17`, but the OLS slope itself is suggestive rather than statistically significant at `α = 0.05`.
- **Empirical 3GPP uplink staircase (bare `$5` ESP32-S3, `~1.83 km` macro cell):**
  - **PRACH Format-0 cliff (`NoEcho v1.1.0`):** `P_50 = -4.21 dBm` (`7/8` hits at `-1.75 dBm`, `0/8` at `-7.50 dBm`).
  - **Msg3 PUSCH / Contention-Resolution cliff (`seq=98`):** between **`+1.50 dBm`** (`g11`, `0/17` `SetupComplete`) and **`+4.00 dBm`** (`g13`, `2/11` `SetupComplete`) — roughly `6–8 dB` above the PRACH cliff.
  - **SRB1 + NAS Auth cliff (`seq=98`):** `0x52` first appeared at **`+8.00 dBm`** (`g15`, `1/8`) and full Auth round-trip (`0x54` + `rrc5`) succeeded reliably at **`+12.00 dBm`** (`g17`, `2/4` full RT, `3/4` `0x52`/`0x54`).

#### Verify & Re-plot

```sh
make clean && make test && make asan
uv run --with matplotlib --with numpy python3 tools/plot_norff_olla.py data/norff_v1.1.0_watcher_olla.json
```
