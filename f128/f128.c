#include "f128.h"




// Addition and Subtraction are the same
f128_element add(f128_element a, f128_element b)
{
    return a ^ b;
}

f128_element sub(f128_element a, f128_element b)
{
    return a ^ b;
}

//negation of a is a
f128_element neg(f128_element a)
{
    return a;
}

f128_element mul(f128_element a, f128_element b)
{
    f128_element result = 0;
 
    for (int i = 0; i < 7; ++i)
    {
        if (b & 1) result ^= a;


        uint8_t carry = a & 0x40;      
        a <<= 1;
        if (carry) a ^= 0x83;          

        b >>= 1;
    }
    return result;
}


f128_element inverse(f128_element a)
{
    if (a == 0) {
        fprintf(stderr, "ERROR: inverse of zero\n");
        exit(1);
    }
   
    return mod_pow(a, 126);
}

// used to calculate the inverse
f128_element mod_pow(f128_element base, uint8_t exp) {
    f128_element result = 1;
    while (exp) {
        if (exp & 1)
            result = mul(result, base);
        base = mul(base, base);
        exp >>= 1;
    }
    return result;
}


f128_element mod_div(f128_element a, f128_element b) {
    if (b == 0) {
        fprintf(stderr, "ERROR: Division by zero element in GF(2^7)\n");
        exit(1);
    }
    if (a == 0) return 0; // 0 / anything is 0

    f128_element inv_b = inverse(b);
    if (inv_b == 0) {
        fprintf(stderr, "ERROR: Inverse of divisor is zero — invalid in field\n");
        exit(1);
    }

    return mul(a, inv_b);
}
