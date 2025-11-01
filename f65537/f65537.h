#ifndef F65537_H
#define F65537_H

#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>

#define MODULUS 65537


typedef uint32_t f65537_element;

// Function declarations
f65537_element add(f65537_element a, f65537_element b);
f65537_element sub(f65537_element a, f65537_element b);
f65537_element neg(f65537_element a);
f65537_element mul(f65537_element a, f65537_element b);
f65537_element mod_div(f65537_element a, f65537_element b);
f65537_element inverse(f65537_element a);
f65537_element mod_pow(f65537_element base, f65537_element exp);

#endif  /// F65537_H
