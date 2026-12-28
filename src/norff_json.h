/* SPDX-License-Identifier: AGPL-3.0-or-later */
#ifndef NORFF_JSON_H
#define NORFF_JSON_H

#include <math.h>
#include <stdarg.h>
#include <stdio.h>

static inline const char *json_number(double value, bool valid, char text[32])
{
	if (!valid || !isfinite(value)) return "null";
	(void)snprintf(text, 32, "%.9g", value);
	return text;
}

static inline bool json_append(char *buf, int limit, int *off, const char *format, ...)
{
	if (*off < 0 || *off >= limit) return false;
	va_list args;
	va_start(args, format);
	const int n = vsnprintf(buf + *off, (size_t)(limit - *off), format, args);
	va_end(args);
	if (n < 0 || n >= limit - *off) return false;
	*off += n;
	return true;
}

#endif
