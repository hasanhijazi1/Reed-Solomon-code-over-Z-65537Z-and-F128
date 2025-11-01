#ifndef F128_H
#define F128_H

#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#define MODULUS 128

typedef uint8_t f128_element;

#define IRREDUCIBLE_POLY 0x83 // x^7  x + 1

f128_element add(f128_element a, f128_element b);
f128_element sub(f128_element a, f128_element b);
f128_element neg(f128_element a);
f128_element mul(f128_element a, f128_element b);
f128_element mod_div(f128_element a, f128_element b);
f128_element inverse(f128_element a);
f128_element mod_pow(f128_element a, f128_element b);

#endif // F128_H