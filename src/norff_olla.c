/* SPDX-License-Identifier: AGPL-3.0-or-later */
/* NoRFF v1.1.0 closed-loop commercial macro-cell UL OLLA & PA-linearity analyzer.
 * Pure C11, NASA Power-of-Ten (<=60 lines/fn, bounded loops, 0 B static .data/.bss). */
#include "norff.h"
#include "norff_json.h"

#include <errno.h>
#include <math.h>
#include <string.h>

/* 3GPP TS 36.213 Table 7.1.7.2.1-1: 1-PRB TBS (bits) for I_TBS = 0..20 (MCS 0..20). */
static const uint16_t k_tbs_1prb[21] = {
	16, 24, 32, 40, 56, 72, 328, 104, 120, 136, 144,
	144, 176, 208, 224, 256, 280, 328, 336, 376, 408
};

static double tbs_for_mcs(unsigned mcs)
{
	/* TS 36.213 Table 8.6.1-1: MCS 0..10 -> I_TBS 0..10; MCS 11..20 -> I_TBS 10..19. */
	if (mcs <= 10U) return (double)k_tbs_1prb[mcs];
	if (mcs <= 20U) return (double)k_tbs_1prb[mcs - 1U];
	return 0.0;
}

static void olla_ols(const double *xs, const double *ys, size_t n,
		     double *slope, double *se, double *t_stat)
{
	*slope = 0.0;
	*se = 0.0;
	*t_stat = 0.0;
	if (n < 3U) return;
	double mx = 0.0, my = 0.0;
	for (size_t i = 0; i < n; i++) {
		mx += xs[i];
		my += ys[i];
	}
	mx /= (double)n;
	my /= (double)n;
	double sxx = 0.0, sxy = 0.0;
	for (size_t i = 0; i < n; i++) {
		const double dx = xs[i] - mx;
		sxx += dx * dx;
		sxy += dx * (ys[i] - my);
	}
	if (sxx <= 1e-12) return;
	const double b = sxy / sxx;
	const double a = my - b * mx;
	double rss = 0.0;
	for (size_t i = 0; i < n; i++) {
		const double e = ys[i] - (a + b * xs[i]);
		rss += e * e;
	}
	*slope = b;
	*se = sqrt((rss / (double)(n - 2U)) / sxx);
	*t_stat = (*se > 1e-12) ? (b / *se) : 0.0;
}

typedef struct {
	uint32_t sc_cnt;
	uint32_t auth_cnt;
	uint32_t temp_n;
	double   temp_sum;
	double   mcs_sum;
	double   tbs_sum;
	uint32_t tbs_n;
	double   cfo_min;
	double   cfo_max;
	double   elapsed_s;
	uint8_t  has_cfo;
} olla_acc_t;

static void acc_attempt_mcs(const norff_olla_attempt_t *att, norff_olla_step_t *st,
			    olla_acc_t *ac)
{
	for (unsigned m = 0U; m < 32U; m++) {
		const uint32_t c = att->mcs_hist[m];
		if (c == 0U) continue;
		st->total_mcs_grants += c;
		if (m <= 28U) {
			st->fresh_grants += c;
			ac->mcs_sum += (double)m * (double)c;
			if ((int)m > st->max_mcs) st->max_mcs = (int)m;
			if (m <= 10U) st->qpsk_grants += c;
			else if (m <= 20U) st->qam16_grants += c;
			if (m <= 20U) {
				ac->tbs_sum += tbs_for_mcs(m) * (double)c;
				ac->tbs_n += c;
			}
		} else {
			st->retx_grants += c;
		}
	}
}

static void finalize_step(norff_olla_step_t *st, const olla_acc_t *ac)
{
	const double na = (double)st->n_attempts;
	st->sc_rate = (double)ac->sc_cnt / na;
	st->auth_rt_rate = (double)ac->auth_cnt / na;
	st->ul_fast_rate = st->ul_grants ? (double)st->ul_fast / (double)st->ul_grants : 0.0;
	st->qpsk_frac = st->fresh_grants ? (double)st->qpsk_grants / (double)st->fresh_grants : 0.0;
	st->qam16_frac = st->fresh_grants ? (double)st->qam16_grants / (double)st->fresh_grants : 0.0;
	st->retx_frac = st->total_mcs_grants ? (double)st->retx_grants / (double)st->total_mcs_grants : 0.0;
	st->mean_mcs = st->fresh_grants ? ac->mcs_sum / (double)st->fresh_grants : NAN;
	st->mean_tbs_bits = ac->tbs_n ? ac->tbs_sum / (double)ac->tbs_n : NAN;
	st->mean_temp_c = ac->temp_n ? ac->temp_sum / (double)ac->temp_n : NAN;
	st->cfo_span_hz = ac->has_cfo ? (ac->cfo_max - ac->cfo_min) : 0.0;
	st->cfo_rate_hz_s = (ac->has_cfo && ac->elapsed_s > 1e-6) ? st->cfo_span_hz / ac->elapsed_s : 0.0;
}

static void classify_regime(norff_olla_report_t *out)
{
	double xs[NORFF_OLLA_MAX_STEPS], ym[NORFF_OLLA_MAX_STEPS];
	double y16[NORFF_OLLA_MAX_STEPS], yr[NORFF_OLLA_MAX_STEPS];
	size_t n = 0U;
	int8_t max_step = -1;
	double best_m = -1.0;
	int8_t best_s = -1;
	for (size_t s = 0; s < NORFF_OLLA_MAX_STEPS; s++) {
		const norff_olla_step_t *st = &out->steps[s];
		if (!st->used || st->fresh_grants == 0U || !isfinite(st->mean_mcs)) continue;
		xs[n] = st->power_dbm;
		ym[n] = st->mean_mcs;
		y16[n] = st->qam16_frac;
		yr[n] = st->retx_frac;
		n++;
		if (st->tx_step > max_step) max_step = st->tx_step;
		if (st->mean_mcs > best_m) {
			best_m = st->mean_mcs;
			best_s = st->tx_step;
		}
	}
	double se_d = 0.0, t_d = 0.0;
	olla_ols(xs, ym, n, &out->mcs_slope_per_db, &out->mcs_slope_se, &out->mcs_slope_t);
	olla_ols(xs, y16, n, &out->qam16_slope_per_db, &se_d, &t_d);
	olla_ols(xs, yr, n, &out->retx_slope_per_db, &se_d, &t_d);
	out->best_step = best_s;
	out->best_mean_mcs = best_s >= 0 ? best_m : NAN;
	out->regime = NORFF_REGIME_PLATEAU_OR_INSUFFICIENT;
	if (out->mcs_slope_per_db > 0.10 && out->mcs_slope_t >= 1.5) {
		out->regime = NORFF_REGIME_SNR_LIMITED;
	} else if (best_s >= 0 && max_step >= 0 && best_s < max_step &&
		   out->steps[max_step].used && isfinite(out->steps[max_step].mean_mcs) &&
		   (best_m - out->steps[max_step].mean_mcs) >= 1.0) {
		out->regime = NORFF_REGIME_PA_COMPRESSION;
	}
}

int norff_olla_analyze(const norff_olla_attempt_t *atts, size_t count,
		       norff_olla_report_t *out)
{
	if (!atts || !out || count == 0U || count > NORFF_OLLA_MAX_ATTEMPTS) return -EINVAL;
	memset(out, 0, sizeof(*out));
	for (size_t s = 0; s < NORFF_OLLA_MAX_STEPS; s++) out->steps[s].max_mcs = -1;
	olla_acc_t acc[NORFF_OLLA_MAX_STEPS];
	memset(acc, 0, sizeof(acc));
	for (size_t i = 0; i < count; i++) {
		const norff_olla_attempt_t *at = &atts[i];
		if (at->tx_step < 0 || at->tx_step >= (int8_t)NORFF_OLLA_MAX_STEPS) continue;
		const size_t s = (size_t)at->tx_step;
		norff_olla_step_t *st = &out->steps[s];
		olla_acc_t *ac = &acc[s];
		st->used = 1U;
		st->tx_step = at->tx_step;
		st->power_dbm = (double)at->power_dbm;
		st->n_attempts++;
		out->n_attempts++;
		st->ul_grants += at->ul_grants;
		st->ul_fast += at->ul_fast;
		ac->sc_cnt += at->setup_complete ? 1U : 0U;
		ac->auth_cnt += (at->auth_0x54 && at->rrc5) ? 1U : 0U;
		ac->elapsed_s += (double)at->elapsed_ms * 0.001;
		if (isfinite(at->temp_c) && at->temp_c > -40.0f && at->temp_c < 130.0f) {
			ac->temp_sum += (double)at->temp_c;
			ac->temp_n++;
		}
		if (isfinite(at->cfo_hz)) {
			if (!ac->has_cfo) { ac->cfo_min = ac->cfo_max = (double)at->cfo_hz; ac->has_cfo = 1U; }
			if ((double)at->cfo_hz < ac->cfo_min) ac->cfo_min = (double)at->cfo_hz;
			if ((double)at->cfo_hz > ac->cfo_max) ac->cfo_max = (double)at->cfo_hz;
		}
		acc_attempt_mcs(at, st, ac);
	}
	for (size_t s = 0; s < NORFF_OLLA_MAX_STEPS; s++) {
		if (!out->steps[s].used) continue;
		finalize_step(&out->steps[s], &acc[s]);
		out->n_steps++;
	}
	classify_regime(out);
	return 0;
}

static const char *regime_name(norff_olla_regime_t rg)
{
	if (rg == NORFF_REGIME_SNR_LIMITED) return "SNR_LIMITED";
	if (rg == NORFF_REGIME_PA_COMPRESSION) return "PA_COMPRESSION";
	return "PLATEAU_OR_INSUFFICIENT";
}

int norff_format_olla_json(const norff_olla_report_t *r, char *buf, int max_len)
{
	if (!r || !buf || max_len < 128) return -1;
	int off = 0;
	char bm[32];
	if (!json_append(buf, max_len, &off,
			 "{\"n_attempts\":%u,\"n_steps\":%u,\"regime\":\"%s\","
			 "\"best_step\":%d,\"best_mean_mcs\":%s,"
			 "\"mcs_slope_per_db\":%.4f,\"mcs_slope_se\":%.4f,\"mcs_slope_t\":%.3f,"
			 "\"qam16_slope_per_db\":%.4f,\"retx_slope_per_db\":%.4f,\"steps\":[",
			 (unsigned)r->n_attempts, (unsigned)r->n_steps, regime_name(r->regime),
			 (int)r->best_step, json_number(r->best_mean_mcs, r->best_step >= 0, bm),
			 r->mcs_slope_per_db, r->mcs_slope_se, r->mcs_slope_t,
			 r->qam16_slope_per_db, r->retx_slope_per_db)) return -1;
	unsigned emitted = 0U;
	for (size_t s = 0; s < NORFF_OLLA_MAX_STEPS; s++) {
		const norff_olla_step_t *st = &r->steps[s];
		if (!st->used) continue;
		char mm[32], mtbs[32], mtmp[32];
		if (!json_append(buf, max_len, &off,
				 "%s{\"step\":%d,\"dbm\":%.2f,\"n_att\":%u,\"sc_rate\":%.4f,"
				 "\"auth_rt_rate\":%.4f,\"ul_grants\":%u,\"ul_fast_rate\":%.4f,"
				 "\"fresh\":%u,\"qpsk_frac\":%.4f,\"qam16_frac\":%.4f,\"retx_frac\":%.4f,"
				 "\"mean_mcs\":%s,\"max_mcs\":%d,\"mean_tbs_bits\":%s,"
				 "\"mean_temp_c\":%s,\"cfo_span_hz\":%.1f,\"cfo_rate_hz_s\":%.2f}",
				 emitted ? "," : "", (int)st->tx_step, st->power_dbm,
				 (unsigned)st->n_attempts, st->sc_rate, st->auth_rt_rate,
				 (unsigned)st->ul_grants, st->ul_fast_rate,
				 (unsigned)st->fresh_grants, st->qpsk_frac, st->qam16_frac, st->retx_frac,
				 json_number(st->mean_mcs, st->fresh_grants > 0U, mm), st->max_mcs,
				 json_number(st->mean_tbs_bits, isfinite(st->mean_tbs_bits), mtbs),
				 json_number(st->mean_temp_c, isfinite(st->mean_temp_c), mtmp),
				 st->cfo_span_hz, st->cfo_rate_hz_s)) return -1;
		emitted++;
	}
	if (!json_append(buf, max_len, &off, "]}")) return -1;
	return off;
}
