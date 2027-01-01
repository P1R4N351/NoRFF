/* SPDX-License-Identifier: AGPL-3.0-or-later */
/* SoftSIM fail-closed gate tests using synthetic dummy TLV only (never real creds). */
#include "softsim_gate.h"

#include <errno.h>
#include <stdio.h>
#include <string.h>

int main(void)
{
	/* Synthetic 130-hex Onomondo-shaped TLV for unit tests only (001-01 dummy). */
	static const char dummy[SOFTSIM_TLV_HEX_LEN + 1U] =
		"0112080910100000000002"
		"021489000100000000000001"
		"032000112233445566778899aabbccddeeff"
		"0420ffeeddccbbaa99887766554433221100"
		"050400000000";
	softsim_gate_t g;
	memset(&g, 0, sizeof(g));
	if (softsim_gate_require_tx(&g) != -EACCES) return 1;
	if (softsim_gate_load_hex(&g, "bad", 3U) != -EINVAL) return 2;
	if (softsim_gate_require_tx(&g) != -EACCES) return 3;
	if (softsim_gate_load_hex(&g, dummy, SOFTSIM_TLV_HEX_LEN) != 0) return 4;
	if (g.mcc != 1U || g.mnc != 1U || !g.armed) return 5;
	if (softsim_gate_require_tx(&g) != 0) return 6;
	softsim_gate_clear(&g);
	if (softsim_gate_require_tx(&g) != -EACCES) return 7;
	puts("test_tx_variant PASS: 7/7 assertions (fail-closed -EACCES verified)");
	return 0;
}
