/* SPDX-License-Identifier: AGPL-3.0-or-later */
/* NoRFF v1.0.0: Standalone bare ESP32-S3 receive-only self-calibrating
 * RX-de-embedded RF transmitter fingerprinting & impairment analyzer. */
#include <math.h>
#include <stdint.h>
#include <stdio.h>
#include <string.h>

#include "esp_heap_caps.h"
#include "esp_sdr/esp_sdr.h"
#include "freertos/FreeRTOS.h"
#include "freertos/task.h"
#include "norff.h"
#include "softsim_gate.h"
#include "nvs_flash.h"
#include "sdr_os.h"
#include "watcher_trial.h"

#define APP_FRAME_CYC    2400000ULL
#define APP_LEAD_US      40U
#define APP_WAIT_US      6000U
#define APP_N_SF         8
#define APP_LTE_TRIES    12
#define APP_WIFI_CAPS    150
#define APP_FULL_JSON_SZ 32768U

static const uint32_t g_lte_targets[4] = { 1937500U, 2120000U, 2605000U, 2650000U };
static const int g_wifi_chans[3] = { 1, 6, 11 };

typedef struct {
	norff_ws_t *ws;
	uint32_t   *words;
	int16_t    *iq40;
	char       *full_json;
	size_t      full_pos;
	int         lte_runs;
	int         wifi_runs;
} app_ctx_t;

#if defined(SDR_BOARD_WATCHER) && SDR_BOARD_WATCHER
static void jcat(app_ctx_t *ctx, const char *s)
{
	if (!ctx || !ctx->full_json || !s || ctx->full_pos + 1U >= APP_FULL_JSON_SZ) return;
	const size_t rem = APP_FULL_JSON_SZ - ctx->full_pos;
	const int w = snprintf(ctx->full_json + ctx->full_pos, rem, "%s", s);
	if (w > 0) ctx->full_pos += ((size_t)w < rem) ? (size_t)w : (rem - 1U);
}
#endif

static void *psram_calloc(size_t n, size_t sz)
{
	void *p = heap_caps_calloc(n, sz, MALLOC_CAP_SPIRAM | MALLOC_CAP_8BIT);
	if (!p) p = heap_caps_calloc(n, sz, MALLOC_CAP_8BIT);
	return p;
}

static void raw_dc_mean(const uint32_t *words, int n, float *di, float *dq)
{
	double si = 0.0, sq = 0.0;
	for (int k = 0; k < n; k++) {
		si += (double)esp_sdr_rx_i(words[k]);
		sq += (double)esp_sdr_rx_q(words[k]);
	}
	*di = (float)(si / (double)n);
	*dq = (float)(sq / (double)n);
}

static bool burst_stats(enum esp_sdr_rate rate, int *max_abs_out, float *rms_out)
{
	struct esp_sdr_rx_burst b = { 0 };
	if (esp_sdr_rx_capture_at(rate, 2048U, &b, 0U, 0U, NULL) != 0 ||
	    !b.words || b.count < 256U) return false;
	float si = 0.0f, sq = 0.0f, s2 = 0.0f;
	int max_abs = 0;
	for (size_t k = 0U; k < b.count; k++) {
		const int ii = (int)esp_sdr_rx_i(b.words[k]);
		const int qq = (int)esp_sdr_rx_q(b.words[k]);
		const int ai = (ii < 0) ? -ii : ii, aq = (qq < 0) ? -qq : qq;
		if (ai > max_abs) max_abs = ai;
		if (aq > max_abs) max_abs = aq;
		si += (float)ii; sq += (float)qq; s2 += (float)(ii * ii + qq * qq);
	}
	const float cnt = (float)b.count;
	const float var = (s2 / cnt) - ((si / cnt) * (si / cnt) + (sq / cnt) * (sq / cnt));
	*max_abs_out = max_abs;
	*rms_out = (var > 0.0f) ? sqrtf(var) : 0.0f;
	return true;
}

static int lock_gain(uint32_t f_khz, int lpf, enum esp_sdr_rate rate, int *pll_ret_out)
{
	static const int gains[7] = { 52, 48, 44, 40, 36, 32, 28 };
	if (esp_sdr_rx_set_lpf(lpf) != 0) sdr_console_printf("[NORFF] lpf=%d err\n", lpf);
	const int pll_ret = esp_sdr_set_freq_khz(f_khz);
	if (pll_ret_out) *pll_ret_out = pll_ret;
	for (int i = 0; i < 7; i++) {
		if (esp_sdr_rx_set_gain(gains[i]) != 0) continue;
		int ok_b = 0, good_b = 0;
		for (int n = 0; n < 3; n++) {
			int max_abs = 0;
			float rms = 0.0f;
			if (!burst_stats(rate, &max_abs, &rms)) continue;
			ok_b++;
			if (max_abs < 200 && rms <= 32.0f) good_b++;
		}
		if (ok_b >= 2 && good_b >= 2) return gains[i];
	}
	(void)esp_sdr_rx_set_gain(28);
	return 28;
}

static int capture_span(enum esp_sdr_rate rate, uint64_t at_cyc, uint32_t max_wait_us,
			uint32_t *words_out, uint64_t *t0_out)
{
	struct esp_sdr_rx_span sp = { 0 };
	if (esp_sdr_rx_capture_span_at(rate, ESP_SDR_RX_SPAN_MAX, at_cyc,
				       max_wait_us, NULL, NULL, &sp) != 0) return -1;
	if (sp.count < ESP_SDR_RX_SPAN_MAX) return -1;
	esp_sdr_rx_span_copy(&sp, 0U, ESP_SDR_RX_SPAN_MAX, words_out);
	if (t0_out) *t0_out = sp.t0;
	return 0;
}

static uint64_t advance_cyc(uint64_t base, uint64_t period, uint64_t lead_cyc)
{
	const uint64_t now = sdr_cycles64() + lead_cyc;
	if (base >= now || period == 0ULL) return base;
	return base + ((now - base + period - 1ULL) / period) * period;
}

static void wait_until_near(uint64_t cap_at)
{
	for (int w = 0; w < 30; w++) {
		const int64_t rem = (int64_t)(cap_at - sdr_cycles64());
		if (rem <= 720000LL) return;
		int64_t ms = (rem - 480000LL) / 240000LL;
		if (ms < 1LL) ms = 1LL;
		if (ms > 10LL) ms = 10LL;
		vTaskDelay(pdMS_TO_TICKS((uint32_t)ms));
	}
}

static bool lock_lte(app_ctx_t *ctx, uint32_t f_khz, novsa_cell_t *cell_out,
		     uint64_t *sf0_cyc_out, int32_t *ppb_out)
{
	(void)esp_sdr_set_freq_corr_ppb(0);
	const int gain = lock_gain(f_khz, ESP_SDR_RX_LPF_AUTO, ESP_SDR_RATE_16MSPS, NULL);
	float max_pss = 0.0f;
	for (int t = 0; t < 16; t++) {
		uint64_t t0 = 0ULL;
		if (capture_span(ESP_SDR_RATE_16MSPS, 0ULL, 0U, ctx->words, &t0) != 0) continue;
		if (novsa_sync_16m(ctx->words, (int)ESP_SDR_RX_SPAN_MAX, &ctx->ws->lte_ws, cell_out) != 0) {
			if (cell_out->pss_metric > max_pss) max_pss = cell_out->pss_metric;
			vTaskDelay(pdMS_TO_TICKS(2));
			continue;
		}
		int64_t sf_off = llround(cell_out->sf_start_16m * 15.0);
		if (cell_out->sf_idx == 5) sf_off += 1200000LL;
		uint64_t sf0_cyc = (uint64_t)((int64_t)t0 + sf_off);
		const int32_t ppb = -(int32_t)lroundf(cell_out->cfo_hz * 1e6f / (float)f_khz);
		(void)esp_sdr_set_freq_corr_ppb(ppb);
		(void)esp_sdr_set_freq_khz(f_khz);
		vTaskDelay(pdMS_TO_TICKS(2));
		cell_out->cfo_hz = -(float)esp_sdr_get_lo_residual_hz();
		const uint64_t fcyc = (uint64_t)((int64_t)APP_FRAME_CYC * (1000000000LL + ppb) / 1000000000LL);
		for (int m = 0; m < 4 && !cell_out->mib_ok; m++) {
			const uint64_t target = advance_cyc(sf0_cyc, fcyc, 480000ULL);
			wait_until_near(target - 12000ULL);
			uint64_t mt0 = 0ULL;
			if (capture_span(ESP_SDR_RATE_16MSPS, target - 12000ULL, APP_WAIT_US, ctx->words, &mt0) == 0) {
				const double sf0_pos = (double)((int64_t)target - (int64_t)mt0) / 15.0;
				if (novsa_decode_mib_16m(ctx->words, (int)ESP_SDR_RX_SPAN_MAX,
							 &ctx->ws->lte_ws, cell_out, sf0_pos) == 0) {
					sf0_cyc = target; break;
				}
			}
		}
		if (cell_out->mib_ok) {
			sdr_console_printf("[NORFF] LOCK f=%lu g=%d pci=%d nprb=%d ports=%d tdd=%d sfn=%d ppb=%ld cfo=%.1f\n",
					   (unsigned long)f_khz, gain, cell_out->pci, cell_out->nprb,
					   cell_out->ports, cell_out->tdd ? 1 : 0, cell_out->sfn,
					   (long)ppb, (double)cell_out->cfo_hz);
			*sf0_cyc_out = sf0_cyc; *ppb_out = ppb;
			return true;
		}
		(void)esp_sdr_set_freq_corr_ppb(0);
		(void)esp_sdr_set_freq_khz(f_khz);
	}
	sdr_console_printf("[NORFF] NO_LOCK f=%lu g=%d max_pss=%.3f\n", (unsigned long)f_khz, gain, (double)max_pss);
	return false;
}

static int run_lte_attempt(app_ctx_t *ctx, uint32_t f_khz, const novsa_cell_t *cell,
			   uint64_t sf0_cyc, uint64_t fcyc, int dk,
			   norff_lte_rff_t *out, int *gain_out, int *pll_out)
{
	const uint32_t f_tune = (uint32_t)((int32_t)f_khz + dk * 15);
	int pll_ret = 0;
	const int gain = lock_gain(f_tune, 12, ESP_SDR_RATE_40MSPS, &pll_ret);
	vTaskDelay(pdMS_TO_TICKS(10));
	novsa_cell_t adj = *cell;
	adj.cfo_hz = -(float)esp_sdr_get_lo_residual_hz();
	norff_lte_acc_t acc;
	norff_lte_acc_init(&acc, f_khz, &adj, dk);
	const uint64_t lead_cyc = (uint64_t)APP_LEAD_US * 240ULL;
	int ok = 0;
	for (int s = 0; s < APP_LTE_TRIES && ok < APP_N_SF; s++) {
		const int sf = (s & 1) ? 5 : 0;
		const uint64_t target = advance_cyc(sf0_cyc + ((uint64_t)sf * fcyc) / 10ULL, fcyc, 720000ULL);
		wait_until_near(target - lead_cyc);
		uint64_t t0 = 0ULL;
		if (capture_span(ESP_SDR_RATE_40MSPS, target - lead_cyc, APP_WAIT_US, ctx->words, &t0) != 0) continue;
		const double lead_40m = (double)((int64_t)target - (int64_t)t0) / 6.0;
		float dci = 0.0f, dcq = 0.0f;
		raw_dc_mean(ctx->words, (int)ESP_SDR_RX_SPAN_MAX, &dci, &dcq);
		novsa_unpack_words(ctx->words, (int)ESP_SDR_RX_SPAN_MAX, ctx->iq40);
		if (norff_lte_acc_sf_40m(ctx->ws, &acc, ctx->iq40, (int)ESP_SDR_RX_SPAN_MAX,
					 sf, lead_40m, dci, dcq) == 0) ok++;
	}
	norff_lte_acc_finish(&acc, out);
	*gain_out = gain;
	*pll_out = pll_ret;
	return ok;
}

static void measure_lte_shift(app_ctx_t *ctx, uint32_t f_khz, const novsa_cell_t *cell,
			      uint64_t sf0_cyc, uint64_t fcyc, int pref_dk)
{
	const int dk = norff_lte_pick_shift(cell->pci, pref_dk);
	norff_lte_rff_t r = { 0 };
	int gain = 0, pll_ret = 0;
	int ok = run_lte_attempt(ctx, f_khz, cell, sf0_cyc, fcyc, dk, &r, &gain, &pll_ret);
	if (!r.ok || r.rs_sinr_db < 14.0f) {
		sdr_console_printf("[NORFF] LTE_RETRY f=%lu dk=%+d sinr=%.2f\n",
				   (unsigned long)f_khz, dk, (double)r.rs_sinr_db);
		norff_lte_rff_t r2 = { 0 };
		int g2 = 0, p2 = 0;
		const int ok2 = run_lte_attempt(ctx, f_khz, cell, sf0_cyc, fcyc, dk, &r2, &g2, &p2);
		if (r2.ok && (!r.ok || r2.rs_sinr_db > r.rs_sinr_db)) {
			r = r2; gain = g2; pll_ret = p2; ok = ok2;
		}
	}
	char json[1536];
	const int written = norff_format_lte_json(&r, json, (int)sizeof(json));
	sdr_console_printf("[NORFF] LTE_RUN f=%lu dk=%+d g=%d pll=%d ok=%d/%d\n",
			   (unsigned long)f_khz, dk, gain, pll_ret, ok, APP_N_SF);
	if (written >= 0) {
		sdr_console_printf("NORFF_LTE_JSON=%s\n", json);
#if defined(SDR_BOARD_WATCHER) && SDR_BOARD_WATCHER
		if (ctx->lte_runs > 0) jcat(ctx, ",");
		jcat(ctx, json);
		ctx->lte_runs++;
#endif
	} else {
		sdr_console_printf("[NORFF] LTE_JSON_ERROR\n");
	}
}

static void run_wifi_chan(app_ctx_t *ctx, int ch)
{
	const uint32_t f_khz = (uint32_t)((2407 + 5 * ch) * 1000 + 312);
	(void)esp_sdr_set_freq_corr_ppb(0);
	const int gain = lock_gain(f_khz, 12, ESP_SDR_RATE_40MSPS, NULL);
	norff_wifi_rff_t *wf = &ctx->ws->wifi_rff;
	norff_wifi_init(wf, ch, 312500.0f);
	for (int i = 0; i < APP_WIFI_CAPS; i++) {
		uint64_t t0 = 0ULL;
		if (capture_span(ESP_SDR_RATE_40MSPS, 0ULL, 0U, ctx->words, &t0) == 0) {
			novsa_unpack_words(ctx->words, (int)ESP_SDR_RX_SPAN_MAX, ctx->iq40);
			norff_wifi_feat_t feats[6];
			const int nf = norff_wifi_scan_40m(ctx->ws, ctx->iq40, (int)ESP_SDR_RX_SPAN_MAX,
							   ch, 312500.0f, feats, 6);
			for (int k = 0; k < nf; k++) norff_wifi_ingest(wf, &feats[k]);
		}
		vTaskDelay(pdMS_TO_TICKS(10));
	}
	norff_wifi_finalize(wf);
	char json[2048];
	const int written = norff_format_wifi_json(wf, json, (int)sizeof(json));
	sdr_console_printf("[NORFF] WIFI_RUN ch=%d g=%d frames=%d clusters=%d\n",
			   ch, gain, wf->n_frames_total, wf->n_clusters);
	if (written >= 0) {
		sdr_console_printf("NORFF_WIFI_JSON=%s\n", json);
#if defined(SDR_BOARD_WATCHER) && SDR_BOARD_WATCHER
		if (ctx->wifi_runs > 0) jcat(ctx, ",");
		jcat(ctx, json);
		ctx->wifi_runs++;
#endif
	} else {
		sdr_console_printf("[NORFF] WIFI_JSON_ERROR\n");
	}
}

static bool alloc_ctx(app_ctx_t *ctx)
{
	memset(ctx, 0, sizeof(*ctx));
	ctx->ws = (norff_ws_t *)psram_calloc(1U, sizeof(*ctx->ws));
	ctx->words = (uint32_t *)psram_calloc(ESP_SDR_RX_SPAN_MAX, sizeof(uint32_t));
	ctx->iq40 = (int16_t *)psram_calloc(ESP_SDR_RX_SPAN_MAX * 2U, sizeof(int16_t));
#if defined(SDR_BOARD_WATCHER) && SDR_BOARD_WATCHER
	ctx->full_json = (char *)psram_calloc(APP_FULL_JSON_SZ, sizeof(char));
	if (!ctx->full_json) return false;
#endif
	return ctx->ws && ctx->words && ctx->iq40;
}

static void free_ctx(app_ctx_t *ctx)
{
	if (!ctx) return;
	free(ctx->ws);
	free(ctx->words);
	free(ctx->iq40);
	free(ctx->full_json);
	memset(ctx, 0, sizeof(*ctx));
}

#if defined(SDR_BOARD_WATCHER) && SDR_BOARD_WATCHER
static void run_all_targets(app_ctx_t *ctx, const wt_ctx_t *trial)
{
	jcat(ctx, "{\"v\":\"" NORFF_VERSION "\",\"app\":\"norff_fw\",\"lte\":[");
	for (int i = 0; i < 4; i++) {
		if (trial && watcher_trial_deadline_reached(trial)) break;
		novsa_cell_t cell;
		uint64_t sf0_cyc = 0ULL;
		int32_t ppb = 0;
		if (!lock_lte(ctx, g_lte_targets[i], &cell, &sf0_cyc, &ppb)) continue;
		const uint64_t fcyc = (uint64_t)((int64_t)APP_FRAME_CYC * (1000000000LL + ppb) / 1000000000LL);
		if (g_lte_targets[i] >= 2645000U) {
			static const int shifts[4] = { -10, 10, -20, 20 };
			for (int j = 0; j < 4; j++) {
				if (trial && watcher_trial_deadline_reached(trial)) break;
				measure_lte_shift(ctx, g_lte_targets[i], &cell, sf0_cyc, fcyc, shifts[j]);
			}
		} else {
			measure_lte_shift(ctx, g_lte_targets[i], &cell, sf0_cyc, fcyc, 10);
			if (!trial || !watcher_trial_deadline_reached(trial)) {
				measure_lte_shift(ctx, g_lte_targets[i], &cell, sf0_cyc, fcyc, -10);
			}
		}
	}
	jcat(ctx, "],\"wifi\":[");
	for (int c = 0; c < 3; c++) {
		if (trial && watcher_trial_deadline_reached(trial)) break;
		run_wifi_chan(ctx, g_wifi_chans[c]);
	}
	jcat(ctx, "]}\n");
}
#else
static void run_all_targets(app_ctx_t *ctx)
{
	for (int i = 0; i < 4; i++) {
		novsa_cell_t cell;
		uint64_t sf0_cyc = 0ULL;
		int32_t ppb = 0;
		if (!lock_lte(ctx, g_lte_targets[i], &cell, &sf0_cyc, &ppb)) continue;
		const uint64_t fcyc = (uint64_t)((int64_t)APP_FRAME_CYC * (1000000000LL + ppb) / 1000000000LL);
		if (g_lte_targets[i] >= 2645000U) {
			static const int shifts[4] = { -10, 10, -20, 20 };
			for (int j = 0; j < 4; j++) {
				measure_lte_shift(ctx, g_lte_targets[i], &cell, sf0_cyc, fcyc, shifts[j]);
			}
		} else {
			measure_lte_shift(ctx, g_lte_targets[i], &cell, sf0_cyc, fcyc, 10);
			measure_lte_shift(ctx, g_lte_targets[i], &cell, sf0_cyc, fcyc, -10);
		}
	}
	for (int c = 0; c < 3; c++) run_wifi_chan(ctx, g_wifi_chans[c]);
}
#endif

void app_main(void)
{
#if defined(SDR_BOARD_WATCHER) && SDR_BOARD_WATCHER
	wt_ctx_t trial;
	if (!watcher_trial_preflight(&trial)) return;
#else
	esp_err_t err = nvs_flash_init();
	if (err == ESP_ERR_NVS_NO_FREE_PAGES || err == ESP_ERR_NVS_NEW_VERSION_FOUND) {
		(void)nvs_flash_erase();
		(void)nvs_flash_init();
	}
#endif
	sdr_os_init();
	if (esp_sdr_init() != 0) {
		sdr_console_printf("[NORFF] esp_sdr_init failed\n");
#if defined(SDR_BOARD_WATCHER) && SDR_BOARD_WATCHER
		watcher_trial_finish(&trial, "norff_fw", "norff", NULL,
				     "{\"app\":\"norff_fw\",\"v\":\"" NORFF_VERSION "\",\"ok\":false,\"reason\":\"sdr_init\"}");
#endif
		return;
	}
	app_ctx_t ctx;
	if (!alloc_ctx(&ctx)) {
		sdr_console_printf("[NORFF] OOM\n");
		free_ctx(&ctx);
#if defined(SDR_BOARD_WATCHER) && SDR_BOARD_WATCHER
		watcher_trial_finish(&trial, "norff_fw", "norff", NULL,
				     "{\"app\":\"norff_fw\",\"v\":\"" NORFF_VERSION "\",\"ok\":false,\"reason\":\"oom\"}");
#endif
		return;
	}
	norff_ws_init(ctx.ws);
	(void)esp_sdr_set_freq_khz(1937500U);
#if defined(SDR_BOARD_WATCHER) && SDR_BOARD_WATCHER
	vTaskDelay(pdMS_TO_TICKS(1000));
#else
	vTaskDelay(pdMS_TO_TICKS(3000));
#endif
#ifdef SDR_ENABLE_TX
	softsim_gate_t gate;
	softsim_gate_clear(&gate);
	sdr_console_printf("[NORFF] v" NORFF_VERSION " mode=rxtx_softsim_gated gate_idle_rc=%d\n",
			   softsim_gate_require_tx(&gate));
#else
	sdr_console_printf("[NORFF] v" NORFF_VERSION " mode=rx_only receive-only RFFI analyzer ready\n");
#endif
#if defined(SDR_BOARD_WATCHER) && SDR_BOARD_WATCHER
	run_all_targets(&ctx, &trial);
	sdr_console_printf("[NORFF] DONE\n");
	char sum[256];
	(void)snprintf(sum, sizeof(sum),
		       "{\"app\":\"norff_fw\",\"v\":\"" NORFF_VERSION "\",\"seq\":%lu,\"ok\":true,\"lte_runs\":%d,\"wifi_chans\":%d,\"reason\":\"done\"}",
		       (unsigned long)trial.seq, ctx.lte_runs, ctx.wifi_runs);
	watcher_trial_finish(&trial, "norff_fw", "norff", ctx.full_json, sum);
#else
	run_all_targets(&ctx);
	sdr_console_printf("[NORFF] DONE\n");
#endif
	free_ctx(&ctx);
}
