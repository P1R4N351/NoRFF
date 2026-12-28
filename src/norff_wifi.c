/* SPDX-License-Identifier: AGPL-3.0-or-later */
/* NoRFF v1.0.0: Blind zero-MAC 40 MS/s 2.4 GHz IEEE 802.11 L-STF/L-LTF RF
 * transmitter fingerprinting & online Mahalanobis clustering.
 * Never decodes SIGNAL, MAC, BSSID, SSID, or payload. Zero heap, 0 B .bss. */
#include "norff.h"

#include <math.h>
#include <stdio.h>
#include <string.h>

#define WF_TWO_PI 6.28318530717958647692
#define WF_PI     3.14159265358979323846

/* IEEE 802.11a/g/n/ax L-LTF frequency-domain sequence (-26..+26, 0 at DC). */
static const int8_t g_lltf_seq[53] = {
	 1,  1, -1, -1,  1,  1, -1,  1, -1,  1,  1,  1,  1,  1,  1, -1, -1,  1,  1, -1,  1, -1,  1,  1,  1,  1,
	 0,
	 1, -1, -1,  1,  1, -1,  1, -1,  1, -1, -1, -1, -1, -1,  1,  1, -1, -1,  1, -1,  1, -1,  1,  1,  1,  1,
};

static const float g_feat_scale[NORFF_WIFI_FEAT_N] = {
	1.5f,   /* cfo_ppm */
	3.5f,   /* lo_leak_dbc */
	1.2f,   /* iq_mirror_db */
	1.5f,   /* ltf_tilt_db */
	0.8f,   /* ltf_ripple_db */
	1.5f,   /* phase_noise_deg */
	3.5f,   /* guard_aclr_dbc */
};

static void wf_chan_freq(int ch, float *hz_out)
{
	*hz_out = (ch == 14) ? 2484.0e6f : ((2407.0f + 5.0f * (float)ch) * 1.0e6f);
}

static void wf_pack_feat(const norff_wifi_feat_t *f, float v[NORFF_WIFI_FEAT_N])
{
	v[0] = f->cfo_ppm;
	v[1] = f->lo_leak_dbc;
	v[2] = f->iq_mirror_db;
	v[3] = f->ltf_tilt_db;
	v[4] = f->ltf_ripple_db;
	v[5] = f->phase_noise_deg;
	v[6] = f->guard_aclr_dbc;
}

static void wf_fft64(const float *x20, int off, int n0, float cfo_rad, float *y_out)
{
	for (int n = 0; n < 64; n++) {
		const float ang = -cfo_rad * (float)(n0 + n);
		const float cr = cosf(ang), si = sinf(ang);
		const float xr = x20[2 * (off + n)], xi = x20[2 * (off + n) + 1];
		y_out[2 * n] = xr * cr - xi * si;
		y_out[2 * n + 1] = xr * si + xi * cr;
	}
	novsa_fft_radix2(y_out, 64, -1);
}

static void wf_fit_tilt_ripple(const float mag_db[53], float *tilt_out, float *rip_out)
{
	float sx = 0.0f, sy = 0.0f, sxx = 0.0f, sxy = 0.0f;
	for (int k = -26; k <= 26; k++) {
		if (k == 0) continue;
		const float x = (float)k, y = mag_db[k + 26];
		sx += x; sy += y; sxx += x * x; sxy += x * y;
	}
	const float slope = (52.0f * sxy - sx * sy) / fmaxf(52.0f * sxx - sx * sx, 1e-6f);
	const float intercept = (sy - slope * sx) / 52.0f;
	float r2 = 0.0f;
	for (int k = -26; k <= 26; k++) {
		if (k == 0) continue;
		const float d = mag_db[k + 26] - (intercept + slope * (float)k);
		r2 += d * d;
	}
	*tilt_out = slope * 52.0f;
	*rip_out = sqrtf(r2 / 52.0f);
}

static bool wf_lltf_is_valid(const float y1[128], const float y2[128], int shift_bins)
{
	float p4 = 0.0f, p_non4 = 0.0f, adj_re = 0.0f, adj_im = 0.0f, adj_mag = 0.0f;
	float pr = 0.0f, pi = 0.0f;
	bool have_prev = false;
	for (int k = -26; k <= 26; k++) {
		if (k == 0) { have_prev = false; continue; }
		const int b = (k - shift_bins) & 63;
		const float s = (float)g_lltf_seq[k + 26];
		const float ar = 0.5f * (y1[2 * b] + y2[2 * b]) * s;
		const float ai = 0.5f * (y1[2 * b + 1] + y2[2 * b + 1]) * s;
		const float p = ar * ar + ai * ai;
		if ((k & 3) == 0) p4 += p;
		else p_non4 += p;
		if (have_prev) {
			adj_re += ar * pr + ai * pi;
			adj_im += ai * pr - ar * pi;
			adj_mag += hypotf(ar, ai) * hypotf(pr, pi);
		}
		pr = ar; pi = ai; have_prev = true;
	}
	if ((p_non4 / 40.0f) < 0.35f * (p4 / 12.0f)) return false;
	const float coh = hypotf(adj_re, adj_im) / fmaxf(adj_mag, 1e-12f);
	return coh >= 0.55f;
}

static bool wf_lltf_metrics(const float y1[128], const float y2[128], int shift_bins,
			    float cfo_ppm, norff_wifi_feat_t *out)
{
	if (!wf_lltf_is_valid(y1, y2, shift_bins)) return false;
	float p_sig = 0.0f, p_noi = 0.0f, p_grd = 0.0f, mag_db[53], ph_err2 = 0.0f, mir = 0.0f;
	for (int k = -26; k <= 26; k++) {
		if (k == 0) continue;
		const int b = (k - shift_bins) & 63;
		const float s = (float)g_lltf_seq[k + 26];
		const float ar = 0.5f * (y1[2 * b] + y2[2 * b]) * s;
		const float ai = 0.5f * (y1[2 * b + 1] + y2[2 * b + 1]) * s;
		const float dr = 0.5f * (y1[2 * b] - y2[2 * b]);
		const float di = 0.5f * (y1[2 * b + 1] - y2[2 * b + 1]);
		p_sig += ar * ar + ai * ai; p_noi += dr * dr + di * di;
		mag_db[k + 26] = 10.0f * log10f(ar * ar + ai * ai + 1e-12f);
		const float pr = y2[2 * b] * y1[2 * b] + y2[2 * b + 1] * y1[2 * b + 1];
		const float pi = y2[2 * b + 1] * y1[2 * b] - y2[2 * b] * y1[2 * b + 1];
		const float pa = atan2f(pi, pr) * (float)(180.0 / WF_PI);
		ph_err2 += pa * pa;
	}
	const float snr_db = 10.0f * log10f(fmaxf(p_sig - p_noi, 1e-9f) / fmaxf(p_noi, 1e-9f));
	const float pn_deg = sqrtf(ph_err2 / 52.0f);
	if (snr_db < 7.0f || pn_deg > 25.0f) return false;
	for (int k = 1; k <= 26; k++) mir += fabsf(mag_db[26 + k] - mag_db[26 - k]);
	for (int k = 28; k <= 31; k++) {
		const int bp = (k - shift_bins) & 63, bn = (-k - shift_bins) & 63;
		p_grd += 0.5f * (y1[2 * bp] * y1[2 * bp] + y1[2 * bp + 1] * y1[2 * bp + 1] +
				 y2[2 * bp] * y2[2 * bp] + y2[2 * bp + 1] * y2[2 * bp + 1] +
				 y1[2 * bn] * y1[2 * bn] + y1[2 * bn + 1] * y1[2 * bn + 1] +
				 y2[2 * bn] * y2[2 * bn] + y2[2 * bn + 1] * y2[2 * bn + 1]);
	}
	const float mean_sig = p_sig / 52.0f;
	if (mean_sig < 3.0f * (p_grd / 8.0f)) return false;
	const int b_dc = (-shift_bins) & 63;
	const float ar_dc = 0.5f * (y1[2 * b_dc] + y2[2 * b_dc]);
	const float ai_dc = 0.5f * (y1[2 * b_dc + 1] + y2[2 * b_dc + 1]);
	memset(out, 0, sizeof(*out));
	out->ok = true; out->cfo_ppm = cfo_ppm; out->snr_db = snr_db;
	out->lo_leak_dbc = 10.0f * log10f((ar_dc * ar_dc + ai_dc * ai_dc) / fmaxf(mean_sig, 1e-12f) + 1e-6f);
	out->iq_mirror_db = mir / 26.0f;
	wf_fit_tilt_ripple(mag_db, &out->ltf_tilt_db, &out->ltf_ripple_db);
	out->phase_noise_deg = pn_deg;
	out->guard_aclr_dbc = 10.0f * log10f((p_grd / 8.0f) / fmaxf(mean_sig, 1e-12f) + 1e-6f);
	return true;
}

static bool wf_extract_lltf(norff_ws_t *ws, const float *x20, int ltf_pos,
			    int shift_bins, int ch, norff_wifi_feat_t *out)
{
	(void)ws;
	float cr = 0.0f, ci = 0.0f;
	for (int i = 0; i < 64; i++) {
		const float ar = x20[2 * (ltf_pos + i)], ai = x20[2 * (ltf_pos + i) + 1];
		const float br = x20[2 * (ltf_pos + 64 + i)], bi = x20[2 * (ltf_pos + 64 + i) + 1];
		cr += br * ar + bi * ai; ci += bi * ar - br * ai;
	}
	const float cfo_rad = atan2f(ci, cr) / 64.0f;
	float fc_hz = 2412.0e6f;
	wf_chan_freq(ch, &fc_hz);
	const float cfo_ppm = (float)((double)cfo_rad * 20.0e6 / WF_TWO_PI) * 1.0e6f / fc_hz;
	if (fabsf(cfo_ppm) > 80.0f) return false;
	float y1[128], y2[128];
	wf_fft64(x20, ltf_pos, 0, cfo_rad, y1);
	wf_fft64(x20, ltf_pos + 64, 64, cfo_rad, y2);
	return wf_lltf_metrics(y1, y2, shift_bins, cfo_ppm, out);
}

int norff_wifi_scan_40m(norff_ws_t *ws, const int16_t *iq40, int n_samp,
			int channel, float lo_shift_hz,
			norff_wifi_feat_t *feats, int max_feats)
{
	if (!ws || !iq40 || !feats || max_feats <= 0 || n_samp < 1024) return 0;
	const int shift_bins = (int)lrintf(lo_shift_hz / 312500.0f);
	const int max_n20 = (n_samp / 2 > 2048) ? 2048 : (n_samp / 2);
	float *x20 = ws->wifi_bb;
	for (int i = 0; i < max_n20; i++) {
		x20[2 * i] = 0.5f * (float)(iq40[4 * i] + iq40[4 * i + 2]);
		x20[2 * i + 1] = 0.5f * (float)(iq40[4 * i + 1] + iq40[4 * i + 3]);
	}
	int found = 0;
	for (int i = 0; i + 360 <= max_n20 && found < max_feats; i += 4) {
		float cr = 0.0f, ci = 0.0f, eng = 0.0f;
		for (int k = 0; k < 64; k++) {
			const float ar = x20[2 * (i + k)], ai = x20[2 * (i + k) + 1];
			const float br = x20[2 * (i + k + 16)], bi = x20[2 * (i + k + 16) + 1];
			cr += br * ar + bi * ai; ci += bi * ar - br * ai;
			eng += br * br + bi * bi;
		}
		if (eng < 64.0f * 49.0f) continue;
		if ((cr * cr + ci * ci) / (eng * eng + 1e-6f) < 0.70f) continue;
		float bm = 0.0f, lm_tab[108];
		int bp_first = -1, bp_last = -1, n_p = 0;
		for (int p = i + 128; p <= i + 232 && p + 128 <= max_n20 && n_p < 108; p++, n_p++) {
			float lr = 0.0f, li = 0.0f, le = 0.0f;
			for (int k = 0; k < 64; k++) {
				const float ar = x20[2 * (p + k)], ai = x20[2 * (p + k) + 1];
				const float br = x20[2 * (p + 64 + k)], bi = x20[2 * (p + 64 + k) + 1];
				lr += br * ar + bi * ai; li += bi * ar - br * ai;
				le += br * br + bi * bi;
			}
			const float lm = (lr * lr + li * li) / (le * le + 1e-6f);
			lm_tab[n_p] = lm;
			if (lm > bm) bm = lm;
		}
		if (bm >= 0.72f) {
			for (int q = 0; q < n_p; q++) {
				if (lm_tab[q] >= 0.85f * bm) {
					if (bp_first < 0) bp_first = i + 128 + q;
					bp_last = i + 128 + q;
				}
			}
			const int bp = (bp_first + bp_last) / 2;
			norff_wifi_feat_t f;
			if (wf_extract_lltf(ws, x20, bp, shift_bins, channel, &f)) {
				feats[found++] = f;
				i = bp + 160;
			} else {
				i += 12;
			}
		}
	}
	return found;
}

void norff_wifi_init(norff_wifi_rff_t *wf, int channel, float lo_shift_hz)
{
	if (!wf) return;
	memset(wf, 0, sizeof(*wf));
	wf->channel = channel;
	wf->lo_shift_hz = lo_shift_hz;
}

static float wf_dist(const float a[NORFF_WIFI_FEAT_N], const float b[NORFF_WIFI_FEAT_N])
{
	float s = 0.0f;
	for (int i = 0; i < NORFF_WIFI_FEAT_N; i++) {
		const float d = (a[i] - b[i]) / g_feat_scale[i];
		s += d * d;
	}
	return sqrtf(s);
}

void norff_wifi_ingest(norff_wifi_rff_t *wf, const norff_wifi_feat_t *f)
{
	if (!wf || !f || !f->ok) return;
	float v[NORFF_WIFI_FEAT_N];
	wf_pack_feat(f, v);
	int best = -1;
	float bd = 1e9f;
	for (int c = 0; c < wf->n_clusters; c++) {
		const float d = wf_dist(v, wf->clust[c].mean);
		if (d < bd) { bd = d; best = c; }
	}
	if (best < 0 || (bd > NORFF_WIFI_D_THR && wf->n_clusters < NORFF_WIFI_MAX_CLUST)) {
		best = wf->n_clusters++;
		memset(&wf->clust[best], 0, sizeof(wf->clust[best]));
	}
	norff_wifi_cluster_t *cl = &wf->clust[best];
	cl->n_frames++;
	const float inv = 1.0f / (float)cl->n_frames;
	for (int i = 0; i < NORFF_WIFI_FEAT_N; i++) {
		const float d1 = v[i] - cl->mean[i];
		cl->mean[i] += d1 * inv;
		const float d2 = v[i] - cl->mean[i];
		cl->m2[i] += d1 * d2;
	}
	cl->snr_db_mean += (f->snr_db - cl->snr_db_mean) * inv;
	wf->n_frames_total++;
}

void norff_wifi_finalize(norff_wifi_rff_t *wf)
{
	if (!wf || wf->n_clusters <= 0) return;
	float intra_sum = 0.0f;
	for (int c = 0; c < wf->n_clusters; c++) {
		norff_wifi_cluster_t *cl = &wf->clust[c];
		float s2 = 0.0f;
		for (int i = 0; i < NORFF_WIFI_FEAT_N; i++) {
			cl->std[i] = (cl->n_frames > 1) ? sqrtf(cl->m2[i] / (float)(cl->n_frames - 1)) : 0.0f;
			const float n = cl->std[i] / g_feat_scale[i];
			s2 += n * n;
		}
		cl->intra_mahal = sqrtf(s2);
		intra_sum += cl->intra_mahal;
	}
	wf->mean_intra_mahal = intra_sum / (float)wf->n_clusters;
	float min_inter = 1e9f;
	for (int a = 0; a < wf->n_clusters; a++) {
		for (int b = a + 1; b < wf->n_clusters; b++) {
			const float d = wf_dist(wf->clust[a].mean, wf->clust[b].mean);
			if (d < min_inter) min_inter = d;
		}
	}
	wf->min_inter_mahal = (wf->n_clusters >= 2) ? min_inter : 0.0f;
	wf->separation_ratio = (wf->n_clusters >= 2)
				       ? (wf->min_inter_mahal / fmaxf(wf->mean_intra_mahal, 0.1f))
				       : 0.0f;
}

int norff_format_wifi_json(const norff_wifi_rff_t *wf, char *buf, int max_len)
{
	if (!wf || !buf || max_len < 64) return 0;
	int off = snprintf(buf, (size_t)max_len,
			   "{\"v\":\"%s\",\"rx_only\":true,\"zero_mac\":true,\"ch\":%d,"
			   "\"lo_shift_hz\":%.1f,\"frames\":%d,\"clusters\":%d,"
			   "\"min_inter\":%.2f,\"mean_intra\":%.2f,\"sep_ratio\":%.2f,\"items\":[",
			   NORFF_VERSION, wf->channel, (double)wf->lo_shift_hz,
			   wf->n_frames_total, wf->n_clusters,
			   (double)wf->min_inter_mahal, (double)wf->mean_intra_mahal,
			   (double)wf->separation_ratio);
	for (int c = 0; c < wf->n_clusters && off < max_len - 32; c++) {
		const norff_wifi_cluster_t *cl = &wf->clust[c];
		off += snprintf(buf + off, (size_t)(max_len - off),
				"%s{\"n\":%d,\"cfo_ppm\":%.2f,\"lo_dbc\":%.1f,\"iq_db\":%.2f,"
				"\"tilt_db\":%.2f,\"rip_db\":%.2f,\"pn_deg\":%.2f,\"aclr_dbc\":%.1f,"
				"\"snr_db\":%.1f,\"intra\":%.2f}",
				c ? "," : "", cl->n_frames, (double)cl->mean[0], (double)cl->mean[1],
				(double)cl->mean[2], (double)cl->mean[3], (double)cl->mean[4],
				(double)cl->mean[5], (double)cl->mean[6],
				(double)cl->snr_db_mean, (double)cl->intra_mahal);
	}
	if (off < max_len - 4) off += snprintf(buf + off, (size_t)(max_len - off), "]}");
	return off;
}
