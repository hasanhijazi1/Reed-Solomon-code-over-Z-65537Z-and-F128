#include "f65537.h"


f65537_element add(f65537_element a, f65537_element b)
{
    f65537_element res = a + b;
    while (res >= MODULUS)
        res -= MODULUS;
    return res;
}

f65537_element sub(f65537_element a, f65537_element b)
{
    int res = a - b;
    return res < 0 ? res + MODULUS : res;
}

f65537_element neg(f65537_element a)
{
    return a != 0 ? MODULUS - a : 0;
}

f65537_element mul(f65537_element a, f65537_element b)
{
    return (uint64_t)(a * b) % MODULUS;
}

// modular exponentiation
f65537_element mod_pow(f65537_element base, f65537_element exp)
{
    f65537_element result = 1;
    base = base % MODULUS;
    while (exp > 0)
    {
        if (exp % 2 == 1)
        { // If exp is odd
            result = (uint64_t)result * base % MODULUS;
        }
        base = (uint64_t)base * base % MODULUS;
        exp = exp / 2;
    }
    return (f65537_element)result;
}

// Using Fermat's Little Theorem
f65537_element inverse(f65537_element a)
{
    if (a == 0)
        return 0;
    f65537_element inv = mod_pow(a, MODULUS - 2);
    // just to make sure the inverse is correct : a . a^-1 = 1
    uint64_t verify = ((uint64_t)inv * a) % MODULUS;
    if (verify != 1)
    {
        printf("Inverse verification failed: %u * %u mod %u = %lu\n", inv, a, MODULUS, verify);
    }
    return inv;
}

f65537_element mod_div(f65537_element a, f65537_element b)
{

    if (b == 0)
        return 0;
    return mul(a, inverse(b));
}
