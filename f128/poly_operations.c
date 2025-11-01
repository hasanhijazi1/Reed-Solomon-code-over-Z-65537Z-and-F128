#include "poly_operations.h"
#include <stdbool.h>

void poly_trim(Polynomial *p)
{
    // Scan from the highest degree downward to find the true degree
    while (p->degree > 0 && p->coeffs[p->degree] == 0)
    {
        p->degree--;
    }

    // If it's the zero polynomial, explicitly zero everything
    if (p->degree == 0 && p->coeffs[0] == 0)
    {
        for (int i = 1; i <= MAX_DEGREE; i++)
        {
            p->coeffs[i] = 0;
        }
    }
}

void print_polynomial(Polynomial P)
{
    int first = 1;
    for (int i = 0; i <= P.degree; i++)
    {
        if (P.coeffs[i] != 0)
        {
            if (!first)
                printf(" + ");
            printf("%d", P.coeffs[i]);
            if (i >= 1)
                printf("x^%d", i);
            first = 0;
        }
    }
    if (first)
        printf("0");
    printf("\n");
}
Polynomial poly_add(Polynomial a, Polynomial b)
{
    Polynomial result;
    poly_zero(&result);

    int max_deg = (a.degree > b.degree) ? a.degree : b.degree;

    for (int i = 0; i <= max_deg; i++)
    {
        result.coeffs[i] = a.coeffs[i] ^ b.coeffs[i]; 
    }

    // Set correct degree
    result.degree = 0;
    for (int i = max_deg; i >= 0; i--)
    {
        if (result.coeffs[i] != 0)
        {
            result.degree = i;
            break;
        }
    }

    return result;
}

Polynomial poly_sub(Polynomial a, Polynomial b)
{
    Polynomial result;
    poly_zero(&result);

    int max_degree = (a.degree > b.degree) ? a.degree : b.degree;

    for (int i = 0; i <= max_degree; i++)
    {
        uint8_t val_a = (i <= a.degree) ? a.coeffs[i] : 0;
        uint8_t val_b = (i <= b.degree) ? b.coeffs[i] : 0;
        result.coeffs[i] = val_a ^ val_b; // XOR for F(2^m)
    }

    result.degree = max_degree;
    poly_trim(&result);
    return result;
}

Polynomial poly_mul(Polynomial a, Polynomial b)
{
    Polynomial result;
    poly_zero(&result);

    for (int i = 0; i <= a.degree; i++)
    {
        for (int j = 0; j <= b.degree; j++)
        {
            int deg = i + j;
            if (deg <= MAX_DEGREE)
            {
                result.coeffs[deg] ^= mul(a.coeffs[i], b.coeffs[j]); // XOR accumulate
            }
        }
    }

    // Set correct degree
    for (int i = MAX_DEGREE; i >= 0; i--)
    {
        if (result.coeffs[i] != 0)
        {
            result.degree = i;
            break;
        }
    }

    return result;
}

Polynomial poly_scalar_div(Polynomial p, f128_element scalar)
{
    Polynomial result;
    for (int i = 0; i <= MAX_DEGREE; i++)
        result.coeffs[i] = 0;

    f128_element inv_scalar = inverse(scalar);

    for (int i = 0; i <= p.degree; i++)
    {
        result.coeffs[i] = mul(p.coeffs[i], inv_scalar);
    }

    result.degree = 0;
    for (int i = MAX_DEGREE; i >= 0; i--)
    {
        if (result.coeffs[i] != 0)
        {
            result.degree = i;
            break;
        }
    }

    return result;
}

void poly_zero(Polynomial *p)
{
    for (int i = 0; i <= MAX_DEGREE; i++)
        p->coeffs[i] = 0;
    p->degree = 0;
}

// Polynomial division: divides a by b to get quotient q and remainder r
void poly_div(Polynomial a, Polynomial b, Polynomial *q, Polynomial *r)
{
    Polynomial quotient, remainder;
    poly_zero(&quotient);
    poly_zero(&remainder);
    remainder = a;

    // printf("Entering poly_div:\n");
    // printf("Dividend (a): ");
    // print_polynomial(a);
    // printf("Divisor  (b): ");
    // print_polynomial(b);
    // printf("Initial remainder degree: %d\n", remainder.degree);
    // printf("Initial divisor degree: %d\n", b.degree);
    while (remainder.degree >= b.degree)
    {
        int deg_diff = remainder.degree - b.degree;

        f128_element lead_rem = remainder.coeffs[remainder.degree];
        f128_element lead_b = b.coeffs[b.degree];

        if (lead_b == 0)
        {
            fprintf(stderr, "ERROR: Divisor has zero leading coefficient!\n");
            print_polynomial(b);
            exit(1);
        }

        if (lead_b == 0)
        {
            fprintf(stderr, "ERROR: Division by zero term in polynomial division.\n");
            exit(1);
        }

        f128_element factor = mod_div(lead_rem, lead_b);
        quotient.coeffs[deg_diff] = factor;
        if (deg_diff > quotient.degree)
            quotient.degree = deg_diff;

     
        Polynomial tmp;
        poly_zero(&tmp);
        for (int i = 0; i <= b.degree; i++)
        {
            tmp.coeffs[i + deg_diff] = mul(b.coeffs[i], factor);
        }
        tmp.degree = b.degree + deg_diff;
        poly_trim(&tmp); // 

     
        remainder = poly_sub(remainder, tmp);
        poly_trim(&remainder);  
 
    }

    *q = quotient;
    *r = remainder;
}
bool poly_equal(Polynomial *a, Polynomial *b)
{
    poly_trim(a);
    poly_trim(b);
    if (a->degree != b->degree)
        return false;
    for (int i = 0; i <= a->degree; i++)
    {
        if (a->coeffs[i] != b->coeffs[i])
            return false;
    }
    return true;
}