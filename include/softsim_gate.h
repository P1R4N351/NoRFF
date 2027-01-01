/* SPDX-License-Identifier: AGPL-3.0-or-later */
/* Fail-closed runtime SoftSIM TLV gate for opt-in RX/TX builds (0 B static .data/.bss). */
#ifndef SOFTSIM_GATE_H_
#define SOFTSIM_GATE_H_

#include <stdbool.h>
#include <stddef.h>
#include <stdint.h>

#define SOFTSIM_TLV_HEX_LEN 130U

typedef struct {
	uint8_t  imsi_bcd[9];
	uint8_t  iccid_bcd[10];
	uint8_t  opc[16];
	uint8_t  ki[16];
	uint16_t mcc;
	uint16_t mnc;
	uint8_t  mnc_digits;
	bool     armed;
} softsim_gate_t;

int softsim_gate_load_hex(softsim_gate_t *g, const char *hex, size_t len);
void softsim_gate_clear(softsim_gate_t *g);
int softsim_gate_require_tx(const softsim_gate_t *g);

static inline float softsim_ta_to_range_m(uint16_t n_ta)
{
	return (float)n_ta * 78.070953f;
}

static inline float softsim_ta_to_rtt_ns(uint16_t n_ta)
{
	return (float)n_ta * 520.833333f;
}

#endif /* SOFTSIM_GATE_H_ */
