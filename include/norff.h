/* SPDX-License-Identifier: AGPL-3.0-or-later */
/* NoRFF v1.0.0: Receive-only, self-calibrating RX-de-embedded physical-layer
 * RF transmitter fingerprinting (RFFI) & hardware impairment analyzer for bare
 * ESP32-S3 (4G LTE 40 MS/s + blind zero-MAC 2.4 GHz Wi-Fi 40 MS/s).
 * Zero heap in DSP, 0 B static .data/.bss, zero PII. */
#ifndef NORFF_H
#define NORFF_H

#include "novsa.h"

#ifdef __cplusplus
extern "C" {
#endif

#define NORFF_RX_ONLY        1
#define NORFF_VERSION        "1.1.0"
#define NORFF_MAX_PORTS      4
#define NORFF_WIFI_MAX_CLUST 8
#define NORFF_WIFI_FEAT_N    7
#define NORFF_WIFI_MAX_FRAMES 900
#define NORFF_WIFI_D_THR     3.0f
#define NORFF_EPS_FLOOR      1.0e-4f

typedef struct {
	/* Zero-PII PHY metadata */
	uint32_t carrier_khz;
	int      lo_shift_sc;       /* e.g. +10 (+150 kHz) or -10 (-150 kHz) */
	bool     deembedded;        /* RX separation has usable support */
	bool     tx_iq_valid;
	bool     ok;
	bool     tdd;
	int      pci;
	int      nprb;
	int      ports;
	int      n_sf_acc;
	float    cfo_hz;
	float    cfo_ppm;
	float    rs_sinr_db;
	/* Self-de-embedded I/Q imbalance */
	float    rx_eps_re;
	float    rx_eps_im;
	float    rx_irr_db;
	float    rx_gain_imb_db;
	float    rx_phase_imb_deg;
	float    tx_eps_re;
	float    tx_eps_im;
	float    tx_irr_db;
	float    tx_gain_imb_db;
	float    tx_phase_imb_deg;
	/* De-embedded TX LO carrier leakage vs empty-guard control */
	float    tx_lo_leak_dbc;
	float    tx_lo_ctrl_dbc;
	float    rx_dc_dbfs;
	/* 4-port TX PA / feeder hardware skew relative to Port 0 */
	float    port_gain_db[NORFF_MAX_PORTS];
	float    port_delay_ns[NORFF_MAX_PORTS];
	float    port_phase_deg[NORFF_MAX_PORTS];
	float    port_xcorr[NORFF_MAX_PORTS];
	/* 40 MS/s out-of-band PA ACLR */
	float    inband_dbfs;
	float    aclr_lo_dbc;
	float    aclr_hi_dbc;
	float    aclr_asym_db;
} norff_lte_rff_t;

typedef struct {
	double   rx_num_re, rx_num_im, rx_den;
	double   tx_num_re, tx_num_im, tx_den;
	double   tx_dc_pow, ctrl_pow, sc_pow;
	double   rx_dc_sum_re, rx_dc_sum_im;
	int64_t  rx_dc_n;
	double   crs_sig_pow, crs_noise_pow;
	int64_t  crs_noise_n;
	double   p_pow[NORFF_MAX_PORTS];
	double   p_xc_re[NORFF_MAX_PORTS], p_xc_im[NORFF_MAX_PORTS];
	double   p_sl_re[NORFF_MAX_PORTS], p_sl_im[NORFF_MAX_PORTS];
	double   p_h0_pow[NORFF_MAX_PORTS];
	double   psd_in_pow, psd_lo_pow, psd_hi_pow;
	int      n_psd_in, n_psd_lo, n_psd_hi;
	int      n_sf_acc;
	uint32_t carrier_khz;
	int      lo_shift_sc;
	int      pci, nprb, ports;
	bool     tdd;
	float    cfo_hz;
} norff_lte_acc_t;

typedef struct {
	bool  ok;
	float cfo_ppm;
	float lo_leak_dbc;
	float iq_mirror_db;
	float ltf_tilt_db;
	float ltf_ripple_db;
	float phase_noise_deg;
	float guard_aclr_dbc;
	float snr_db;
} norff_wifi_feat_t;

typedef struct {
	int   n_frames;
	float mean[NORFF_WIFI_FEAT_N];
	float m2[NORFF_WIFI_FEAT_N];
	float std[NORFF_WIFI_FEAT_N];
	float snr_db_mean;
	float intra_mahal;
} norff_wifi_cluster_t;

typedef struct {
	float feature[NORFF_WIFI_FEAT_N];
	float snr;
} norff_wifi_sample_t;

typedef struct {
	int                  channel;
	float                lo_shift_hz;
	int                  n_frames_total;
	int                  n_capacity_dropped;
	int                  n_nonfinite_dropped;
	norff_wifi_sample_t  samples[NORFF_WIFI_MAX_FRAMES];
	int                  n_clusters;
	norff_wifi_cluster_t clust[NORFF_WIFI_MAX_CLUST];
	float                min_inter_mahal;
	float                mean_intra_mahal;
	float                separation_ratio;
} norff_wifi_rff_t;

typedef struct {
	bool       ready;
	novsa_ws_t lte_ws;
	/* Shifted-LO LTE working arrays (0 B static .bss) */
	float      h0_re[NOVSA_MAX_SC];
	float      h0_im[NOVSA_MAX_SC];
	float      y_sym_re[NOVSA_NFFT];
	float      y_sym_im[NOVSA_NFFT];
	float      crs_r[2 * NOVSA_MAX_PRB];
	float      crs_i[2 * NOVSA_MAX_PRB];
	float      crs_hr[4][2 * NOVSA_MAX_PRB];
	float      crs_hi[4][2 * NOVSA_MAX_PRB];
	float      psd_acc[NOVSA_NFFT];
	/* Wi-Fi L-STF/L-LTF working arrays */
	float      wifi_bb[2 * 2048];
	float      wifi_fft[2 * 64];
	norff_wifi_rff_t wifi_rff;
} norff_ws_t;

void norff_ws_init(norff_ws_t *ws);

/* Shifted-LO 40 MS/s LTE self-de-embedding & hardware impairment analyzer. */
int  norff_lte_pick_shift(int pci, int pref_dk);
void norff_lte_acc_init(norff_lte_acc_t *acc, uint32_t carrier_khz,
			const novsa_cell_t *cell, int lo_shift_sc);
int  norff_lte_acc_sf_40m(norff_ws_t *ws, norff_lte_acc_t *acc,
			  const int16_t *iq40, int n_samp, int sf,
			  double lead_40m, float rx_dc_i, float rx_dc_q);
void norff_lte_acc_finish(const norff_lte_acc_t *acc, norff_lte_rff_t *out);

/* Blind zero-MAC 40 MS/s 2.4 GHz Wi-Fi RFFI & deterministic batch clustering. */
void norff_wifi_init(norff_wifi_rff_t *wf, int channel, float lo_shift_hz);
int  norff_wifi_scan_40m(norff_ws_t *ws, const int16_t *iq40, int n_samp,
			 int channel, float lo_shift_hz,
			 norff_wifi_feat_t *feats, int max_feats);
void norff_wifi_ingest(norff_wifi_rff_t *wf, const norff_wifi_feat_t *f);
void norff_wifi_finalize(norff_wifi_rff_t *wf);

/* Strict zero-PII RFC-8259 JSON formatters. */
int  norff_format_lte_json(const norff_lte_rff_t *r, char *buf, int max_len);
int  norff_format_wifi_json(const norff_wifi_rff_t *wf, char *buf, int max_len);

/* Closed-loop commercial macro-cell UL OLLA & PA-linearity tomography (v1.1.0). */
#define NORFF_OLLA_MAX_ATTEMPTS 128U
#define NORFF_OLLA_MAX_STEPS    18U

typedef struct {
	int8_t   tx_step;         /* ESP32-S3 TX gain step (0..17) */
	float    power_dbm;       /* nominal TX power (dBm) */
	uint32_t elapsed_ms;      /* window/attempt duration (ms) */
	float    temp_c;          /* hardware die temperature (C), NAN if absent */
	float    cfo_hz;          /* residual DL CRS CFO (Hz) */
	uint8_t  setup_complete;  /* 1 if RRC SetupComplete reached */
	uint8_t  auth_0x52;       /* NAS Auth Request count */
	uint8_t  auth_0x54;       /* NAS Auth Reject count */
	uint8_t  rrc5;            /* RRC Release count */
	uint16_t ul_grants;
	uint16_t ul_fast;
	uint16_t mcs_hist[32];    /* non-CQI UL DCI 0 grants by MCS 0..31 */
} norff_olla_attempt_t;

typedef struct {
	uint8_t  used;
	int8_t   tx_step;
	double   power_dbm;
	uint32_t n_attempts;
	double   sc_rate;
	double   auth_rt_rate;
	uint32_t ul_grants;
	uint32_t ul_fast;
	double   ul_fast_rate;
	uint32_t total_mcs_grants;
	uint32_t fresh_grants;    /* MCS 0..28 */
	uint32_t qpsk_grants;     /* MCS 0..10 */
	uint32_t qam16_grants;    /* MCS 11..20 */
	uint32_t retx_grants;     /* MCS 29..31 */
	double   qpsk_frac;
	double   qam16_frac;
	double   retx_frac;
	double   mean_mcs;        /* over fresh 0..28 */
	int      max_mcs;         /* max fresh 0..28, -1 if none */
	double   mean_tbs_bits;   /* TS 36.213 1-PRB TBS over MCS 0..20 */
	double   mean_temp_c;
	double   cfo_span_hz;
	double   cfo_rate_hz_s;
} norff_olla_step_t;

typedef enum {
	NORFF_REGIME_PLATEAU_OR_INSUFFICIENT = 0,
	NORFF_REGIME_SNR_LIMITED = 1,
	NORFF_REGIME_PA_COMPRESSION = 2,
} norff_olla_regime_t;

typedef struct {
	uint32_t n_attempts;
	uint32_t n_steps;
	double   mcs_slope_per_db;
	double   mcs_slope_se;
	double   mcs_slope_t;
	double   qam16_slope_per_db;
	double   retx_slope_per_db;
	int8_t   best_step;
	double   best_mean_mcs;
	norff_olla_regime_t regime;
	norff_olla_step_t steps[NORFF_OLLA_MAX_STEPS];
} norff_olla_report_t;

int  norff_olla_analyze(const norff_olla_attempt_t *atts, size_t count,
			norff_olla_report_t *out);
int  norff_format_olla_json(const norff_olla_report_t *r, char *buf, int max_len);

#ifdef __cplusplus
}
#endif

#endif /* NORFF_H */
