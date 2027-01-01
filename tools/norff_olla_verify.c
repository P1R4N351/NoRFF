/* SPDX-License-Identifier: AGPL-3.0-or-later */
/* NoRFF v1.1.0 OLLA CSV -> RFC-8259 JSON verifier CLI. */
#include "norff.h"

#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

static void parse_hist_field(char *s, uint16_t hist[32])
{
	char *cur = s;
	for (unsigned tok = 0U; tok < 32U && cur && *cur; tok++) {
		char *semi = strchr(cur, ';');
		if (semi) *semi = '\0';
		unsigned m = 0U, c = 0U;
		if (sscanf(cur, "%u:%u", &m, &c) == 2 && m < 32U) hist[m] = (uint16_t)c;
		cur = semi ? semi + 1 : NULL;
	}
}

static size_t load_olla_csv(FILE *fp, norff_olla_attempt_t *out, size_t max_n)
{
	char line[512];
	size_t n = 0U;
	for (unsigned row = 0U; row < 512U && n < max_n && fgets(line, sizeof(line), fp); row++) {
		if (line[0] == '#' || line[0] == '\n' || line[0] == '\r') continue;
		if (line[0] == 's' || line[0] == 'S') continue;
		int step = 0, sc = 0, a52 = 0, a54 = 0, rrc5 = 0;
		unsigned ms = 0U, ulg = 0U, ulf = 0U;
		float dbm = 0.0f, temp = -999.0f, cfo = 0.0f;
		char hbuf[256] = "";
		const int got = sscanf(line, "%d,%f,%u,%f,%f,%d,%d,%d,%d,%u,%u,%255s",
				       &step, &dbm, &ms, &temp, &cfo, &sc, &a52, &a54, &rrc5,
				       &ulg, &ulf, hbuf);
		if (got < 11) continue;
		norff_olla_attempt_t att;
		memset(&att, 0, sizeof(att));
		att.tx_step = (int8_t)step;
		att.power_dbm = dbm;
		att.elapsed_ms = ms;
		att.temp_c = temp > -40.0f ? temp : NAN;
		att.cfo_hz = cfo;
		att.setup_complete = (uint8_t)(sc ? 1 : 0);
		att.auth_0x52 = (uint8_t)(a52 ? 1 : 0);
		att.auth_0x54 = (uint8_t)(a54 ? 1 : 0);
		att.rrc5 = (uint8_t)(rrc5 ? 1 : 0);
		att.ul_grants = (uint16_t)ulg;
		att.ul_fast = (uint16_t)ulf;
		if (got >= 12) parse_hist_field(hbuf, att.mcs_hist);
		out[n++] = att;
	}
	return n;
}

int main(void)
{
	norff_olla_attempt_t atts[NORFF_OLLA_MAX_ATTEMPTS];
	const size_t n = load_olla_csv(stdin, atts, NORFF_OLLA_MAX_ATTEMPTS);
	if (n == 0U) {
		fprintf(stderr, "norff_olla_verify: no rows\n");
		return 2;
	}
	norff_olla_report_t rep;
	if (norff_olla_analyze(atts, n, &rep) != 0) return 3;
	char json[4096];
	if (norff_format_olla_json(&rep, json, (int)sizeof(json)) <= 0) return 4;
	puts(json);
	return 0;
}
