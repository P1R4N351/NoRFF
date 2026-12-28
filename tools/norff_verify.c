/* SPDX-License-Identifier: AGPL-3.0-or-later */
/* Host CLI verifier for NoRFF v1.0.0: reads raw esp_sdr_rx 10-bit IQ files. */
#include "norff.h"

#include <math.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

static uint32_t *read_words(const char *path, int *n_out)
{
	FILE *fp = fopen(path, "rb");
	if (!fp) return NULL;
	if (fseek(fp, 0, SEEK_END) != 0) { (void)fclose(fp); return NULL; }
	const long sz = ftell(fp);
	if (sz <= 0 || (sz % 4L) != 0 || sz > 4L * 1024L * 1024L) {
		(void)fclose(fp);
		return NULL;
	}
	if (fseek(fp, 0, SEEK_SET) != 0) { (void)fclose(fp); return NULL; }
	const size_t n = (size_t)(sz / 4L);
	uint32_t *buf = (uint32_t *)malloc(n * sizeof(uint32_t));
	if (!buf) { (void)fclose(fp); return NULL; }
	if (fread(buf, sizeof(uint32_t), n, fp) != n) {
		free(buf);
		(void)fclose(fp);
		return NULL;
	}
	(void)fclose(fp);
	*n_out = (int)n;
	return buf;
}

static void raw_dc_mean(const uint32_t *words, int n, float *di, float *dq)
{
	double si = 0.0, sq = 0.0;
	for (int k = 0; k < n; k++) {
		si += (double)((int32_t)(words[k] << 12) >> 22);
		sq += (double)((int32_t)(words[k] << 22) >> 22);
	}
	*di = (float)(si / (double)n);
	*dq = (float)(sq / (double)n);
}

static int run_lte(int argc, char **argv)
{
	/* --lte <carrier_khz> <pci> <nprb> <ports> <cfo_hz> <lo_shift_sc> <lead_40m> <sf0_file> [sf1_file ...] */
	if (argc < 10) return 2;
	norff_ws_t *ws = (norff_ws_t *)calloc(1U, sizeof(*ws));
	if (!ws) return 4;
	norff_ws_init(ws);
	novsa_cell_t cell;
	memset(&cell, 0, sizeof(cell));
	cell.ok = true; cell.mib_ok = true;
	const uint32_t f_khz = (uint32_t)strtoul(argv[2], NULL, 10);
	cell.pci = atoi(argv[3]);
	cell.nprb = atoi(argv[4]);
	cell.ports = atoi(argv[5]);
	cell.cfo_hz = (float)strtod(argv[6], NULL);
	const int dk = atoi(argv[7]);
	const double lead_40m = strtod(argv[8], NULL);
	norff_lte_acc_t acc;
	norff_lte_acc_init(&acc, f_khz, &cell, dk);
	for (int a = 9; a < argc; a++) {
		int n = 0;
		uint32_t *words = read_words(argv[a], &n);
		if (!words) { free(ws); return 3; }
		int16_t *iq = (int16_t *)malloc((size_t)n * 2U * sizeof(int16_t));
		if (!iq) { free(words); free(ws); return 4; }
		float dci = 0.0f, dcq = 0.0f;
		raw_dc_mean(words, n, &dci, &dcq);
		novsa_unpack_words(words, n, iq);
		(void)norff_lte_acc_sf_40m(ws, &acc, iq, n, (a - 9) % 10, lead_40m, dci, dcq);
		free(iq); free(words);
	}
	norff_lte_rff_t out;
	norff_lte_acc_finish(&acc, &out);
	char json[2048];
	const int written = norff_format_lte_json(&out, json, (int)sizeof(json));
	if (written >= 0) puts(json);
	free(ws);
	return written >= 0 ? 0 : 5;
}

static int run_wifi(int argc, char **argv)
{
	/* --wifi <channel> <lo_shift_hz> <file1> [file2 ...] */
	if (argc < 5) return 2;
	norff_ws_t *ws = (norff_ws_t *)calloc(1U, sizeof(*ws));
	if (!ws) return 4;
	norff_ws_init(ws);
	const int ch = atoi(argv[2]);
	const float shift = (float)strtod(argv[3], NULL);
	norff_wifi_rff_t *wf = &ws->wifi_rff;
	norff_wifi_init(wf, ch, shift);
	for (int a = 4; a < argc; a++) {
		int n = 0;
		uint32_t *words = read_words(argv[a], &n);
		if (!words) { free(ws); return 3; }
		int16_t *iq = (int16_t *)malloc((size_t)n * 2U * sizeof(int16_t));
		if (!iq) { free(words); free(ws); return 4; }
		novsa_unpack_words(words, n, iq);
		norff_wifi_feat_t feats[8];
		const int nf = norff_wifi_scan_40m(ws, iq, n, ch, shift, feats, 8);
		for (int i = 0; i < nf; i++) norff_wifi_ingest(wf, &feats[i]);
		free(iq); free(words);
	}
	norff_wifi_finalize(wf);
	char json[2048];
	const int written = norff_format_wifi_json(wf, json, (int)sizeof(json));
	if (written >= 0) puts(json);
	free(ws);
	return written >= 0 ? 0 : 5;
}

int main(int argc, char **argv)
{
	if (argc >= 2 && strcmp(argv[1], "--lte") == 0) return run_lte(argc, argv);
	if (argc >= 2 && strcmp(argv[1], "--wifi") == 0) return run_wifi(argc, argv);
	fprintf(stderr, "usage: norff_verify --lte <khz> <pci> <nprb> <ports> <cfo> <dk> <lead40> <files...>\n");
	fprintf(stderr, "       norff_verify --wifi <ch> <lo_shift_hz> <files...>\n");
	return 2;
}
