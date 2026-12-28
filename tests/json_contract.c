/* SPDX-License-Identifier: AGPL-3.0-or-later */
#include "norff.h"
#include <assert.h>
#include <math.h>
#include <string.h>

static void wifi_json(const float *order, char *json, int max_len)
{
	norff_wifi_rff_t wf;
	norff_wifi_init(&wf, 1, 312500);
	for (int i = 0; i < 3; i++) {
		const norff_wifi_feat_t sample = { .ok = true, .cfo_ppm = order[i], .snr_db = 25.0f };
		norff_wifi_ingest(&wf, &sample);
	}
	const norff_wifi_feat_t bad = { .ok = true, .cfo_ppm = NAN, .snr_db = 25.0f };
	norff_wifi_ingest(&wf, &bad);
	norff_wifi_finalize(&wf);
	assert(wf.n_frames_total == 3 && wf.n_nonfinite_dropped == 1);
	const int n = norff_format_wifi_json(&wf, json, max_len);
	assert(n > 0 && (size_t)n == strlen(json));
	assert(norff_format_wifi_json(&wf, json, n) == -1);
	assert(norff_format_wifi_json(&wf, json, n + 1) == n);
}

int main(void)
{
	char a[2048], b[2048];
	const float first[] = { 0, 4, 6 }, second[] = { 0, 6, 4 };
	wifi_json(first, a, sizeof(a));
	wifi_json(second, b, sizeof(b));
	assert(strcmp(a, b) == 0);

	norff_lte_rff_t lte = { .ok = true, .rs_sinr_db = NAN, .cfo_hz = INFINITY, .ports = 1 };
	assert(norff_format_lte_json(&lte, a, sizeof(a)) > 0);
	assert(strstr(a, "\"sinr_db\":null") && strstr(a, "\"cfo_hz\":null"));
	assert(strstr(a, "\"rx_irr_db\":null") && strstr(a, "\"port_delay_ns\":[0,null,null,null]"));
	norff_wifi_rff_t empty = {0};
	assert(norff_format_wifi_json(&empty, a, sizeof(a)) > 0);
	assert(strstr(a, "\"sep_ratio\":null") && strstr(a, "\"min_inter\":null"));
	return 0;
}
