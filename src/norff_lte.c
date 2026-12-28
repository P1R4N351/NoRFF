/* SPDX-License-Identifier: AGPL-3.0-or-later */
/* NoRFF v1.0.0: Self-calibrating shifted-LO 40 MS/s 4G LTE RX/TX I/Q
 * imbalance de-embedding, TX LO carrier leakage, 4-port PA/feeder skew,
 * and out-of-band ACLR analyzer. Zero heap, 0 B static .data/.bss. */
#include "norff.h"
#include "norff_json.h"

#include <math.h>
#include <stdio.h>
#include <string.h>

#define NR_PI      3.14159265358979323846
#define NR_TWO_PI  6.28318530717958647692
#define NR_SQRT1_2 0.70710678118654752440f

void norff_ws_init(norff_ws_t *ws)
{
	if (!ws) return;
	memset(ws, 0, sizeof(*ws));
	novsa_ws_init(&ws->lte_ws);
	ws->ready = true;
}

static double sym_start_30m(int l)
{
	static const int starts[NOVSA_SYMS] = {
		160, 2352, 4544, 6736, 8928, 11120, 13312,
		15520, 17712, 19904, 22096, 24288, 26480, 28672,
	};
	return (l >= 0 && l < NOVSA_SYMS) ? (double)starts[l] : 0.0;
}

static int rf_to_bin(int s_idx, int dk)
{
	return (s_idx - dk) & (NOVSA_NFFT - 1);
}

static int k_to_rf(int k_log, int nprb)
{
	const int half = 6 * nprb;
	return (k_log < half) ? (k_log - half) : (1 + k_log - half);
}

static int rf_to_k(int s_idx, int nprb)
{
	const int half = 6 * nprb;
	if (s_idx == 0 || s_idx < -half || s_idx > half) return -1;
	return (s_idx < 0) ? (s_idx + half) : (s_idx + half - 1);
}

static float cp_corr_40m(const int16_t *iq40, int n_samp, int base, double *cfo_hz)
{
	static const int soff[4] = { 208, 3063, 5917, 8771 };
	static const int cp_l[4] = { 208, 188, 188, 188 };
	const int lag = 2667;
	float sr = 0.0f, si = 0.0f, ex = 0.0f, ey = 0.0f;
	for (int s = 0; s < 4; s++) {
		const int p = base + soff[s];
		for (int i = 1; i <= cp_l[s]; i++) {
			const int a = p - i, b = a + lag;
			if (a < 0 || b >= n_samp) return 0.0f;
			const float ar = (float)iq40[2 * a], ai = (float)iq40[2 * a + 1];
			const float br = (float)iq40[2 * b], bi = (float)iq40[2 * b + 1];
			sr += ar * br + ai * bi;
			si += ai * br - ar * bi;
			ex += ar * ar + ai * ai;
			ey += br * br + bi * bi;
		}
	}
	if (cfo_hz != NULL) {
		*cfo_hz = -atan2((double)si, (double)sr) * NOVSA_FS_40M / (NR_TWO_PI * (double)lag);
	}
	return sqrtf(sr * sr + si * si) / (sqrtf(ex * ey) + 1e-6f);
}

static double coarse_sym0_40m(const int16_t *iq40, int n_samp, double lead_40m)
{
	const int lo = (int)floor(lead_40m) - 1600;
	const int hi = (int)ceil(lead_40m) + 1600;
	double best = lead_40m;
	float bm = -1.0f;
	for (int p = lo; p <= hi; p += 32) {
		if (p < 4 || p + 12000 >= n_samp) continue;
		const float m = cp_corr_40m(iq40, n_samp, p, NULL);
		if (m > bm) { bm = m; best = (double)p; }
	}
	return best;
}

static void crs_gen_ref(int sf, int l, int port, int pci, int nprb,
			float rr[2 * NOVSA_MAX_PRB], float ri[2 * NOVSA_MAX_PRB], int *v_out)
{
	const int ns = 2 * sf + (l / 7), ls = l % 7;
	const uint32_t c_init = 1024U * (uint32_t)(7 * (ns + 1) + ls + 1) *
				(uint32_t)(2 * pci + 1) + (uint32_t)(2 * pci + 1);
	uint32_t x1 = 0U, x2 = 0U;
	novsa_gold_init(c_init, &x1, &x2);
	const int skip = 2 * (110 - nprb);
	for (int i = 0; i < skip; i++) (void)novsa_gold_bit(&x1, &x2);
	for (int m = 0; m < 2 * nprb; m++) {
		rr[m] = novsa_gold_bit(&x1, &x2) ? -NR_SQRT1_2 : NR_SQRT1_2;
		ri[m] = novsa_gold_bit(&x1, &x2) ? -NR_SQRT1_2 : NR_SQRT1_2;
	}
	int v = 0;
	if (port == 0) v = (ls == 0) ? 0 : 3;
	else if (port == 1) v = (ls == 0) ? 3 : 0;
	else if (port == 2) v = (ns & 1) ? 3 : 0;
	else v = (ns & 1) ? 0 : 3;
	*v_out = (v + (pci % 6)) % 6;
}

static double fine_timing_cir_shifted(norff_ws_t *ws, const int16_t *iq40, int n_samp,
				      const norff_lte_acc_t *acc, int sf, double sym0_40m)
{
	const double step = NOVSA_FS_40M / NOVSA_FS_30M;
	float *fb = ws->lte_ws.fft_buf;
	novsa_resample_sym_40m(iq40, n_samp, sym0_40m + 160.0 * step,
			       acc->cfo_hz, &ws->lte_ws, fb);
	novsa_fft_radix2(fb, NOVSA_NFFT, -1);
	int shift = 0;
	crs_gen_ref(sf, 0, 0, acc->pci, acc->nprb, ws->crs_r, ws->crs_i, &shift);
	float *sc = ws->lte_ws.scratch;
	memset(sc, 0, 512U * sizeof(float));
	const int n_crs = 2 * acc->nprb;
	for (int m = 0; m < n_crs; m++) {
		const int b = rf_to_bin(k_to_rf(6 * m + shift, acc->nprb), acc->lo_shift_sc);
		const float yr = fb[2 * b], yi = fb[2 * b + 1];
		const float w = 0.5f * (1.0f - cosf((float)(NR_TWO_PI * (double)m / (double)(n_crs - 1))));
		const int db = (m < acc->nprb) ? (256 - acc->nprb + m) : (m - acc->nprb);
		sc[2 * db] = w * (yr * ws->crs_r[m] + yi * ws->crs_i[m]);
		sc[2 * db + 1] = w * (yi * ws->crs_r[m] - yr * ws->crs_i[m]);
	}
	novsa_fft_radix2(sc, 256, 1);
	int pk = 0;
	float pk_e = -1.0f;
	for (int i = 0; i < 256; i++) {
		const float e = sc[2 * i] * sc[2 * i] + sc[2 * i + 1] * sc[2 * i + 1];
		if (e > pk_e) { pk_e = e; pk = i; }
	}
	const int p0 = (pk + 255) & 255, p2 = (pk + 1) & 255;
	const float e0 = sc[2 * p0] * sc[2 * p0] + sc[2 * p0 + 1] * sc[2 * p0 + 1];
	const float e2 = sc[2 * p2] * sc[2 * p2] + sc[2 * p2 + 1] * sc[2 * p2 + 1];
	const float den = e0 - 2.0f * pk_e + e2;
	const float sub = (fabsf(den) > 1e-9f) ? (0.5f * (e0 - e2) / den) : 0.0f;
	const float spk = ((pk > 128) ? (float)(pk - 256) : (float)pk) +
			  ((sub > -0.6f && sub < 0.6f) ? sub : 0.0f);
	return sym0_40m + ((double)spk / (256.0 * 90000.0)) * NOVSA_FS_40M;
}

static void interp_crs_grid(const float *hr, const float *hi, int shift, int nprb,
			    float *out_r, float *out_i)
{
	const int n_sc = 12 * nprb, n_crs = 2 * nprb;
	int cur = 0;
	for (int k = 0; k < n_sc; k++) {
		const int kl = 6 * cur + shift;
		if (k <= kl) { out_r[k] = hr[cur]; out_i[k] = hi[cur]; continue; }
		for (int g = 0; g < 2 && cur + 1 < n_crs - 1 && 6 * (cur + 1) + shift < k; g++) cur++;
		if (cur + 1 >= n_crs) { out_r[k] = hr[n_crs - 1]; out_i[k] = hi[n_crs - 1]; continue; }
		const int ka = 6 * cur + shift, kb = 6 * (cur + 1) + shift;
		const float t = (float)(k - ka) / (float)(kb - ka);
		out_r[k] = hr[cur] + t * (hr[cur + 1] - hr[cur]);
		out_i[k] = hi[cur] + t * (hi[cur + 1] - hi[cur]);
	}
}

static void acc_port_skew(norff_lte_acc_t *acc, const float *h0_r, const float *h0_i,
			  const float *hp_r, const float *hp_i, int shift, int nprb, int port)
{
	const int n_crs = 2 * nprb;
	double prev_re = 0.0, prev_im = 0.0, prev_mag = 0.0;
	bool have_prev = false;
	for (int m = 0; m < n_crs; m++) {
		const int k = 6 * m + shift;
		const double a_r = hp_r[m], a_i = hp_i[m];
		const double b_r = h0_r[k], b_i = h0_i[k];
		acc->p_pow[port] += a_r * a_r + a_i * a_i;
		acc->p_h0_pow[port] += b_r * b_r + b_i * b_i;
		const double cr = a_r * b_r + a_i * b_i;
		const double ci = a_i * b_r - a_r * b_i;
		const double mag = hypot(cr, ci);
		if (have_prev) {
			acc->p_sl_re[port] += cr * prev_re + ci * prev_im;
			acc->p_sl_im[port] += ci * prev_re - cr * prev_im;
			acc->p_xc_re[port] += mag * prev_mag;
		}
		prev_re = cr; prev_im = ci; prev_mag = mag; have_prev = true;
	}
}

static int refine_sf_cfo_05ms(norff_ws_t *ws, const norff_lte_acc_t *acc,
			      const int16_t *iq40, int n_samp, int sf,
			      double sym0, float *cfo_out)
{
	const double step = NOVSA_FS_40M / NOVSA_FS_30M;
	const int n_crs = 2 * acc->nprb;
	float *fb = ws->lte_ws.fft_buf;
	int sh0 = 0, sh7 = 0;
	crs_gen_ref(sf, 0, 0, acc->pci, acc->nprb, ws->crs_r, ws->crs_i, &sh0);
	novsa_resample_sym_40m(iq40, n_samp, sym0 + sym_start_30m(0) * step,
			       acc->cfo_hz, &ws->lte_ws, fb);
	novsa_fft_radix2(fb, NOVSA_NFFT, -1);
	float sig = 0.0f, noi = 0.0f;
	for (int m = 0; m < n_crs; m++) {
		const int b = rf_to_bin(k_to_rf(6 * m + sh0, acc->nprb), acc->lo_shift_sc);
		const float hr = fb[2 * b] * ws->crs_r[m] + fb[2 * b + 1] * ws->crs_i[m];
		const float hi = fb[2 * b + 1] * ws->crs_r[m] - fb[2 * b] * ws->crs_i[m];
		ws->crs_hr[0][m] = hr; ws->crs_hi[0][m] = hi;
		sig += hr * hr + hi * hi;
		if (m > 0) {
			const float dr = hr - ws->crs_hr[0][m - 1], di = hi - ws->crs_hi[0][m - 1];
			noi += dr * dr + di * di;
		}
	}
	const float sn = 0.5f * noi / (float)((n_crs > 1) ? (n_crs - 1) : 1);
	const float mp = sig / (float)n_crs;
	if (10.0f * log10f(fmaxf((mp - sn) / fmaxf(sn, 1e-12f), 1e-4f)) < 10.0f) return -2;
	crs_gen_ref(sf, 7, 0, acc->pci, acc->nprb, ws->y_sym_re, ws->y_sym_im, &sh7);
	novsa_resample_sym_40m(iq40, n_samp, sym0 + sym_start_30m(7) * step,
			       acc->cfo_hz, &ws->lte_ws, fb);
	novsa_fft_radix2(fb, NOVSA_NFFT, -1);
	double sr = 0.0, si = 0.0;
	for (int m = 0; m < n_crs; m++) {
		const int b = rf_to_bin(k_to_rf(6 * m + sh7, acc->nprb), acc->lo_shift_sc);
		const float h7r = fb[2 * b] * ws->y_sym_re[m] + fb[2 * b + 1] * ws->y_sym_im[m];
		const float h7i = fb[2 * b + 1] * ws->y_sym_re[m] - fb[2 * b] * ws->y_sym_im[m];
		sr += (double)(h7r * ws->crs_hr[0][m] + h7i * ws->crs_hi[0][m]);
		si += (double)(h7i * ws->crs_hr[0][m] - h7r * ws->crs_hi[0][m]);
	}
	const double phi_dk = NR_TWO_PI * (double)acc->lo_shift_sc * 15000.0 * 0.0005;
	const double c = cos(phi_dk), s = sin(phi_dk);
	const double rr = sr * c - si * s, ri = sr * s + si * c;
	const double d_cfo = atan2(ri, rr) / (NR_TWO_PI * 0.0005);
	*cfo_out = acc->cfo_hz + (float)d_cfo;
	return 0;
}

static bool resolve_cfo(const int16_t *iq, int n, double coarse, int dk,
			float crs_hz, float *resolved)
{
	/* CP gives an independent branch reference. Remove the configured LO
	 * shift and fold at the exact lag period before comparing with CRS. */
	const double cp_period = NOVSA_FS_40M / 2667.0;
	double cp_hz = 0.0;
	if (cp_corr_40m(iq, n, (int)coarse, &cp_hz) < 0.22f) return false;
	cp_hz = remainder(cp_hz + (double)dk * 15000.0, cp_period);
	const double branch = (double)crs_hz + 2000.0 * round((cp_hz - (double)crs_hz) / 2000.0);
	if (fabs(branch - cp_hz) > 450.0 || fabs(branch) > 6500.0) return false;
	*resolved = (float)branch;
	return true;
}

int norff_lte_pick_shift(int pci, int pref_dk)
{
	const int bad = ((pci % 3) + 2) % 3;
	const int rem = ((pref_dk % 3) + 3) % 3;
	if (pref_dk == 0) return 0;
	if (rem == bad) return pref_dk + ((pref_dk > 0) ? 1 : -1);
	return pref_dk;
}

static void acc_iq_imbalance(norff_ws_t *ws, norff_lte_acc_t *acc,
			     const float *fb, int shift0, int n_crs,
			     float cfo_sf, double sym_t_s)
{
	const int dk = acc->lo_shift_sc, half = 6 * acc->nprb;
	const double phi_rx = 2.0 * NR_TWO_PI * (double)cfo_sf * sym_t_s;
	const float crx = (float)cos(phi_rx), srx = (float)sin(phi_rx);
	for (int m = 0; m < n_crs; m++) {
		const int k = 6 * m + shift0;
		const int s_idx = k_to_rf(k, acc->nprb);
		if (s_idx < -(half - 12) || s_idx > (half - 12) || s_idx == 0) continue;
		const int s_tx = -s_idx;
		const int s_rx = -s_idx + 2 * dk;
		if (s_tx == 0 || s_rx == 0 || s_rx < -(half - 6) || s_rx > (half - 6)) continue;
		const float rr = ws->crs_r[m], ri = ws->crs_i[m];
		const float hr = ws->crs_hr[0][m], hi = ws->crs_hi[0][m];
		const float y_r = hr * rr - hi * ri;
		const float y_i = hr * ri + hi * rr;
		const int k_rx = rf_to_k(s_rx, acc->nprb);
		const bool rx_crs = (k_rx >= 0) &&
				    ((k_rx % 6) == shift0 ||
				     (acc->ports >= 2 && (k_rx % 6) == ((shift0 + 3) % 6)));
		/* RX image carries exp(-j*4*pi*cfo*t) after -cfo derotation; undo it. */
		if (!rx_crs) {
			const int b_rx = rf_to_bin(s_rx, dk);
			const float erx_r = fb[2 * b_rx] * crx - fb[2 * b_rx + 1] * srx;
			const float erx_i = fb[2 * b_rx] * srx + fb[2 * b_rx + 1] * crx;
			acc->rx_num_re += (double)(erx_r * y_r - erx_i * y_i);
			acc->rx_num_im += (double)(erx_r * y_i + erx_i * y_r);
			acc->rx_den += (double)(y_r * y_r + y_i * y_i);
		}
		/* TX image at m_tx = rf_to_bin(-s_idx, dk), reference = H_0[-s_idx] * conj(P_0[s_idx]) */
		const int k_tx = rf_to_k(s_tx, acc->nprb);
		if (k_tx < 0) continue;
		const int b_tx = rf_to_bin(s_tx, dk);
		const float etx_r = fb[2 * b_tx], etx_i = fb[2 * b_tx + 1];
		const float htr = ws->h0_re[k_tx], hti = ws->h0_im[k_tx];
		const float ur = htr * rr + hti * ri;
		const float ui = hti * rr - htr * ri;
		acc->tx_num_re += (double)(etx_r * ur + etx_i * ui);
		acc->tx_num_im += (double)(etx_i * ur - etx_r * ui);
		acc->tx_den += (double)(ur * ur + ui * ui);
	}
}

static void process_crs_sym(norff_ws_t *ws, norff_lte_acc_t *acc, int sf, int l,
			    const float *fb, float cfo_sf, double sym_t_s)
{
	const int n_crs = 2 * acc->nprb;
	int shift0 = 0;
	crs_gen_ref(sf, l, 0, acc->pci, acc->nprb, ws->crs_r, ws->crs_i, &shift0);
	for (int m = 0; m < n_crs; m++) {
		const int b = rf_to_bin(k_to_rf(6 * m + shift0, acc->nprb), acc->lo_shift_sc);
		const float yr = fb[2 * b], yi = fb[2 * b + 1];
		const float hr = yr * ws->crs_r[m] + yi * ws->crs_i[m];
		const float hi = yi * ws->crs_r[m] - yr * ws->crs_i[m];
		ws->crs_hr[0][m] = hr; ws->crs_hi[0][m] = hi;
		acc->crs_sig_pow += (double)(hr * hr + hi * hi);
		if (m > 0) {
			const float dr = hr - ws->crs_hr[0][m - 1], di = hi - ws->crs_hi[0][m - 1];
			acc->crs_noise_pow += (double)(dr * dr + di * di);
			acc->crs_noise_n++;
		}
	}
	interp_crs_grid(ws->crs_hr[0], ws->crs_hi[0], shift0, acc->nprb, ws->h0_re, ws->h0_im);
	acc->p_pow[0] += 0.0;
	if (l == 0) {
		for (int m = 0; m < n_crs; m++) {
			acc->p_pow[0] += (double)(ws->crs_hr[0][m] * ws->crs_hr[0][m] +
						  ws->crs_hi[0][m] * ws->crs_hi[0][m]);
		}
		acc->p_h0_pow[0] = acc->p_pow[0];
	}
	if (acc->lo_shift_sc != 0) acc_iq_imbalance(ws, acc, fb, shift0, n_crs, cfo_sf, sym_t_s);
	if (acc->ports >= 2) {
		float p1r[2 * NOVSA_MAX_PRB], p1i[2 * NOVSA_MAX_PRB];
		int sh1 = 0;
		crs_gen_ref(sf, l, 1, acc->pci, acc->nprb, p1r, p1i, &sh1);
		for (int m = 0; m < n_crs; m++) {
			const int b = rf_to_bin(k_to_rf(6 * m + sh1, acc->nprb), acc->lo_shift_sc);
			const float yr = fb[2 * b], yi = fb[2 * b + 1];
			ws->crs_hr[1][m] = yr * p1r[m] + yi * p1i[m];
			ws->crs_hi[1][m] = yi * p1r[m] - yr * p1i[m];
		}
		acc_port_skew(acc, ws->h0_re, ws->h0_im, ws->crs_hr[1], ws->crs_hi[1], sh1, acc->nprb, 1);
	}
}

static void process_p23_sym(norff_ws_t *ws, norff_lte_acc_t *acc, int sf, int l, const float *fb)
{
	if (acc->ports < 4) return;
	const int n_crs = 2 * acc->nprb;
	for (int p = 2; p < 4; p++) {
		float pr[2 * NOVSA_MAX_PRB], pi[2 * NOVSA_MAX_PRB];
		int sh = 0;
		crs_gen_ref(sf, l, p, acc->pci, acc->nprb, pr, pi, &sh);
		for (int m = 0; m < n_crs; m++) {
			const int b = rf_to_bin(k_to_rf(6 * m + sh, acc->nprb), acc->lo_shift_sc);
			const float yr = fb[2 * b], yi = fb[2 * b + 1];
			ws->crs_hr[p][m] = yr * pr[m] + yi * pi[m];
			ws->crs_hi[p][m] = yi * pr[m] - yr * pi[m];
		}
		acc_port_skew(acc, ws->h0_re, ws->h0_im, ws->crs_hr[p], ws->crs_hi[p], sh, acc->nprb, p);
	}
}

static void acc_aclr_40m(norff_ws_t *ws, norff_lte_acc_t *acc, const int16_t *iq40, int n_samp)
{
	float *fb = ws->lte_ws.fft_buf;
	const double df_shift = (double)acc->lo_shift_sc * 15000.0;
	const double bw_half = (double)acc->nprb * 90000.0; /* +-9.0 MHz for 100 PRB */
	const int n_seg = (n_samp >= 4096) ? ((n_samp - 2048) / 2048) : 0;
	const int max_seg = (n_seg > 16) ? 16 : n_seg;
	if (max_seg <= 0) return;
	memset(ws->psd_acc, 0, sizeof(ws->psd_acc));
	for (int seg = 0; seg < max_seg; seg++) {
		const int off = seg * 2048;
		for (int i = 0; i < NOVSA_NFFT; i++) {
			const float w = 0.5f * (1.0f - cosf((float)(NR_TWO_PI * (double)i / 2047.0)));
			fb[2 * i] = w * (float)iq40[2 * (off + i)];
			fb[2 * i + 1] = w * (float)iq40[2 * (off + i) + 1];
		}
		novsa_fft_radix2(fb, NOVSA_NFFT, -1);
		for (int b = 0; b < NOVSA_NFFT; b++) {
			ws->psd_acc[b] += fb[2 * b] * fb[2 * b] + fb[2 * b + 1] * fb[2 * b + 1];
		}
	}
	const double bin_hz = NOVSA_FS_40M / (double)NOVSA_NFFT;
	const double scale = 1.0 / ((double)max_seg * (double)NOVSA_NFFT * (double)NOVSA_NFFT * 0.375 * 262144.0);
	for (int b = 0; b < NOVSA_NFFT; b++) {
		const int sb = (b >= 1024) ? (b - 2048) : b;
		const double f_tx = (double)sb * bin_hz + df_shift;
		const double p = (double)ws->psd_acc[b] * scale;
		if (fabs(f_tx) <= bw_half && fabs(f_tx) > 30000.0) { acc->psd_in_pow += p; acc->n_psd_in++; }
		else if (f_tx >= -(bw_half + 4500000.0) && f_tx <= -(bw_half + 500000.0)) { acc->psd_lo_pow += p; acc->n_psd_lo++; }
		else if (f_tx >= (bw_half + 500000.0) && f_tx <= (bw_half + 4500000.0)) { acc->psd_hi_pow += p; acc->n_psd_hi++; }
	}
}

void norff_lte_acc_init(norff_lte_acc_t *acc, uint32_t carrier_khz,
			const novsa_cell_t *cell, int lo_shift_sc)
{
	if (!acc) return;
	memset(acc, 0, sizeof(*acc));
	acc->carrier_khz = carrier_khz;
	acc->lo_shift_sc = lo_shift_sc;
	if (!cell) return;
	acc->pci = cell->pci;
	acc->nprb = cell->nprb;
	acc->ports = cell->ports;
	acc->tdd = cell->tdd;
	acc->cfo_hz = cell->cfo_hz;
}

int norff_lte_acc_sf_40m(norff_ws_t *ws, norff_lte_acc_t *acc,
			 const int16_t *iq40, int n_samp, int sf,
			 double lead_40m, float rx_dc_i, float rx_dc_q)
{
	if (!ws || !acc || !iq40 || !ws->ready || !novsa_valid_nprb(acc->nprb) || n_samp < 16000) {
		return -1;
	}
	if (!isfinite(lead_40m) || lead_40m < 0.0 || lead_40m > (double)n_samp ||
	    !isfinite(acc->cfo_hz) || acc->lo_shift_sc < -128 || acc->lo_shift_sc > 128) return -1;
	const double coarse = coarse_sym0_40m(iq40, n_samp, lead_40m);
	const double sym0 = fine_timing_cir_shifted(ws, iq40, n_samp, acc, sf, coarse);
	float cfo_sf = acc->cfo_hz;
	if (refine_sf_cfo_05ms(ws, acc, iq40, n_samp, sf, sym0, &cfo_sf) != 0 ||
	    !resolve_cfo(iq40, n_samp, coarse, acc->lo_shift_sc, cfo_sf, &cfo_sf)) return -2;
	const double step = NOVSA_FS_40M / NOVSA_FS_30M;
	const int dk = acc->lo_shift_sc;
	const int b_txdc = (-dk) & (NOVSA_NFFT - 1);
	const int b_ctrl = rf_to_bin(6 * acc->nprb + 24, dk);
	double txdc_re = 0.0, txdc_im = 0.0, ctrl_re = 0.0, ctrl_im = 0.0;
	for (int l = 0; l < NOVSA_SYMS; l++) {
		float *fb = ws->lte_ws.fft_buf;
		const double start_40m = sym0 + sym_start_30m(l) * step;
		const double sym_t_s = (start_40m + 1024.0 * step) / NOVSA_FS_40M;
		novsa_resample_sym_40m(iq40, n_samp, start_40m,
				       cfo_sf, &ws->lte_ws, fb);
		novsa_fft_radix2(fb, NOVSA_NFFT, -1);
		const double phi = NR_TWO_PI * (double)dk * 15000.0 * (sym_start_30m(l) / NOVSA_FS_30M);
		const float cp = (float)cos(phi), sp = (float)sin(phi);
		txdc_re += (double)(fb[2 * b_txdc] * cp - fb[2 * b_txdc + 1] * sp);
		txdc_im += (double)(fb[2 * b_txdc] * sp + fb[2 * b_txdc + 1] * cp);
		ctrl_re += (double)(fb[2 * b_ctrl] * cp - fb[2 * b_ctrl + 1] * sp);
		ctrl_im += (double)(fb[2 * b_ctrl] * sp + fb[2 * b_ctrl + 1] * cp);
		if (l == 0 || l == 4 || l == 7 || l == 11) process_crs_sym(ws, acc, sf, l, fb, cfo_sf, sym_t_s);
		else if (l == 1 || l == 8) process_p23_sym(ws, acc, sf, l, fb);
	}
	acc->cfo_hz = (acc->n_sf_acc == 0) ? cfo_sf :
		      (acc->cfo_hz + (cfo_sf - acc->cfo_hz) / (float)(acc->n_sf_acc + 1));
	acc->tx_dc_pow += (txdc_re * txdc_re + txdc_im * txdc_im) / 196.0;
	acc->ctrl_pow += (ctrl_re * ctrl_re + ctrl_im * ctrl_im) / 196.0;
	acc->rx_dc_sum_re += (double)rx_dc_i;
	acc->rx_dc_sum_im += (double)rx_dc_q;
	acc->rx_dc_n++;
	acc_aclr_40m(ws, acc, iq40, n_samp);
	acc->n_sf_acc++;
	return 0;
}

static void finish_iq_and_lo(const norff_lte_acc_t *acc, norff_lte_rff_t *out)
{
	if (acc->lo_shift_sc != 0 && acc->rx_den > 1e-6) {
		out->deembedded = true;
		out->rx_eps_re = (float)(acc->rx_num_re / acc->rx_den);
		out->rx_eps_im = (float)(acc->rx_num_im / acc->rx_den);
		const float rm = hypotf(out->rx_eps_re, out->rx_eps_im);
		out->rx_irr_db = -20.0f * log10f(fmaxf(rm, NORFF_EPS_FLOOR));
		const float ga = fmaxf(0.1f, (1.0f - out->rx_eps_re) / fmaxf(0.1f, 1.0f + out->rx_eps_re));
		out->rx_gain_imb_db = 20.0f * log10f(ga);
		out->rx_phase_imb_deg = -2.0f * out->rx_eps_im * (float)(180.0 / NR_PI);
	}
	if (acc->lo_shift_sc != 0 && acc->tx_den > 1e-6) {
		out->tx_iq_valid = true;
		out->tx_eps_re = (float)(acc->tx_num_re / acc->tx_den);
		out->tx_eps_im = (float)(acc->tx_num_im / acc->tx_den);
		const float tm = hypotf(out->tx_eps_re, out->tx_eps_im);
		out->tx_irr_db = -20.0f * log10f(fmaxf(tm, NORFF_EPS_FLOOR));
		const float ga = fmaxf(0.1f, (1.0f - out->tx_eps_re) / fmaxf(0.1f, 1.0f + out->tx_eps_re));
		out->tx_gain_imb_db = 20.0f * log10f(ga);
		out->tx_phase_imb_deg = -2.0f * out->tx_eps_im * (float)(180.0 / NR_PI);
	}
	const double p_sc = fmax(acc->crs_sig_pow / fmax((double)(acc->n_sf_acc * 4 * 2 * acc->nprb), 1.0), 1e-12);
	const double n_sf = fmax((double)acc->n_sf_acc, 1.0);
	out->tx_lo_leak_dbc = (float)(10.0 * log10(fmax(acc->tx_dc_pow / n_sf, 1e-12) / p_sc));
	out->tx_lo_ctrl_dbc = (float)(10.0 * log10(fmax(acc->ctrl_pow / n_sf, 1e-12) / p_sc));
	if (acc->rx_dc_n > 0) {
		const double dr = acc->rx_dc_sum_re / (double)acc->rx_dc_n;
		const double di = acc->rx_dc_sum_im / (double)acc->rx_dc_n;
		out->rx_dc_dbfs = (float)(10.0 * log10((dr * dr + di * di) / 262144.0 + 1e-12));
	}
}

void norff_lte_acc_finish(const norff_lte_acc_t *acc, norff_lte_rff_t *out)
{
	if (!acc || !out) return;
	memset(out, 0, sizeof(*out));
	out->carrier_khz = acc->carrier_khz;
	out->lo_shift_sc = acc->lo_shift_sc;
	out->pci = acc->pci; out->nprb = acc->nprb; out->ports = acc->ports;
	out->tdd = acc->tdd; out->n_sf_acc = acc->n_sf_acc; out->cfo_hz = acc->cfo_hz;
	const double f_hz = (double)acc->carrier_khz * 1000.0;
	out->cfo_ppm = (f_hz > 1.0) ? (float)((double)acc->cfo_hz * 1.0e6 / f_hz) : 0.0f;
	if (acc->n_sf_acc <= 0) return;
	out->ok = true;
	const double sig_n = (acc->crs_noise_n > 0) ? (0.5 * acc->crs_noise_pow / (double)acc->crs_noise_n) : 1e-9;
	const double mean_p = acc->crs_sig_pow / fmax((double)(acc->n_sf_acc * 4 * 2 * acc->nprb), 1.0);
	out->rs_sinr_db = (float)(10.0 * log10(fmax((mean_p - sig_n) / fmax(sig_n, 1e-12), 1e-4)));
	finish_iq_and_lo(acc, out);
	out->port_xcorr[0] = 1.0f;
	for (int p = 1; p < acc->ports && p < NORFF_MAX_PORTS; p++) {
		if (acc->p_h0_pow[p] <= 1e-9 || acc->p_pow[p] <= 1e-9) continue;
		out->port_gain_db[p] = (float)(10.0 * log10(acc->p_pow[p] / acc->p_h0_pow[p]));
		const double sl_ang = atan2(acc->p_sl_im[p], acc->p_sl_re[p]);
		out->port_delay_ns[p] = (float)(-sl_ang / (NR_TWO_PI * 90000.0) * 1.0e9);
		out->port_phase_deg[p] = (float)(sl_ang * (180.0 / NR_PI));
		out->port_xcorr[p] = (float)(hypot(acc->p_sl_re[p], acc->p_sl_im[p]) /
					     fmax(acc->p_xc_re[p], 1e-12));
	}
	if (acc->n_psd_in > 0 && acc->n_psd_lo > 0 && acc->n_psd_hi > 0) {
		const double pin = fmax(acc->psd_in_pow / (double)acc->n_psd_in, 1e-15);
		const double plo = fmax(acc->psd_lo_pow / (double)acc->n_psd_lo, 1e-15);
		const double phi = fmax(acc->psd_hi_pow / (double)acc->n_psd_hi, 1e-15);
		out->inband_dbfs = (float)(10.0 * log10(pin));
		out->aclr_lo_dbc = (float)(10.0 * log10(plo / pin));
		out->aclr_hi_dbc = (float)(10.0 * log10(phi / pin));
		out->aclr_asym_db = out->aclr_hi_dbc - out->aclr_lo_dbc;
	}
}

static bool format_lte_levels(const norff_lte_rff_t *r, char *buf, int limit, int *off)
{
	char n[16][32];
	return json_append(buf, limit, off,
		"\"cfo_hz\":%s,\"cfo_ppm\":%s,\"sinr_db\":%s,"
		"\"rx_irr_db\":%s,\"rx_gain_db\":%s,\"rx_phase_deg\":%s,"
		"\"tx_irr_db\":%s,\"tx_gain_db\":%s,\"tx_phase_deg\":%s,"
		"\"tx_lo_dbc\":%s,\"tx_lo_ctrl_dbc\":%s,\"rx_dc_dbfs\":%s,"
		"\"inband_dbfs\":%s,\"aclr_lo_dbc\":%s,\"aclr_hi_dbc\":%s,\"aclr_asym_db\":%s,",
		json_number(r->cfo_hz, r->ok, n[0]), json_number(r->cfo_ppm, r->ok, n[1]),
		json_number(r->rs_sinr_db, r->ok, n[2]),
		json_number(r->rx_irr_db, r->deembedded, n[3]),
		json_number(r->rx_gain_imb_db, r->deembedded, n[4]),
		json_number(r->rx_phase_imb_deg, r->deembedded, n[5]),
		json_number(r->tx_irr_db, r->tx_iq_valid, n[6]),
		json_number(r->tx_gain_imb_db, r->tx_iq_valid, n[7]),
		json_number(r->tx_phase_imb_deg, r->tx_iq_valid, n[8]),
		json_number(r->tx_lo_leak_dbc, r->ok && r->lo_shift_sc != 0, n[9]),
		json_number(r->tx_lo_ctrl_dbc, r->ok && r->lo_shift_sc != 0, n[10]),
		json_number(r->rx_dc_dbfs, r->ok, n[11]), json_number(r->inband_dbfs, r->ok, n[12]),
		json_number(r->aclr_lo_dbc, r->ok, n[13]), json_number(r->aclr_hi_dbc, r->ok, n[14]),
		json_number(r->aclr_asym_db, r->ok, n[15]));
}

static bool format_ports(const char *key, const float *values, int ports,
			 bool available, bool comma, char *buf, int limit, int *off)
{
	char n[4][32];
	return json_append(buf, limit, off, "%s\"%s\":[%s,%s,%s,%s]", comma ? "," : "", key,
		json_number(values[0], available && ports > 0, n[0]),
		json_number(values[1], available && ports > 1, n[1]),
		json_number(values[2], available && ports > 2, n[2]),
		json_number(values[3], available && ports > 3, n[3]));
}

int norff_format_lte_json(const norff_lte_rff_t *r, char *buf, int max_len)
{
	if (!r || !buf || max_len < 1 || r->ports < 0 || r->ports > NORFF_MAX_PORTS) return -1;
	int off = 0;
	if (!json_append(buf, max_len, &off,
		"{\"v\":\"%s\",\"rx_only\":true,\"carrier_khz\":%lu,\"lo_shift_sc\":%d,\"deembedded\":%s,"
		"\"ok\":%s,\"tdd\":%s,\"pci\":%d,\"nprb\":%d,\"ports\":%d,\"n_sf\":%d,",
		NORFF_VERSION, (unsigned long)r->carrier_khz, r->lo_shift_sc, r->deembedded ? "true" : "false",
		r->ok ? "true" : "false", r->tdd ? "true" : "false", r->pci, r->nprb, r->ports, r->n_sf_acc) ||
	    !format_lte_levels(r, buf, max_len, &off) ||
	    !format_ports("port_gain_db", r->port_gain_db, r->ports, r->ok, false, buf, max_len, &off) ||
	    !format_ports("port_delay_ns", r->port_delay_ns, r->ports, r->ok, true, buf, max_len, &off) ||
	    !format_ports("port_phase_deg", r->port_phase_deg, r->ports, r->ok, true, buf, max_len, &off) ||
	    !format_ports("port_xcorr", r->port_xcorr, r->ports, r->ok, true, buf, max_len, &off) ||
	    !json_append(buf, max_len, &off, "}")) return -1;
	return off;
}
