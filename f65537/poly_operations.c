#include "poly_operations.h"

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
  
    for (int i = 0; i <= MAX_DEGREE; i++)
        result.coeffs[i] = 0;

    int max_deg = (a.degree > b.degree) ? a.degree : b.degree;

    for (int i = 0; i <= max_deg; i++)
    {
        result.coeffs[i] = add(a.coeffs[i], b.coeffs[i]);
    }

    // Set correct degree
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

Polynomial poly_sub(Polynomial a, Polynomial b)
{
    Polynomial result;
    poly_zero(&result);

    int max_degree = (a.degree > b.degree) ? a.degree : b.degree;

    for (int i = 0; i <= max_degree; i++)
    {
        uint32_t val_a = (i <= a.degree) ? a.coeffs[i] : 0;
        uint32_t val_b = (i <= b.degree) ? b.coeffs[i] : 0;
        result.coeffs[i] = (val_a + 65537 - val_b) % 65537;
    }

    result.degree = max_degree;
    while (result.degree > 0 && result.coeffs[result.degree] == 0)
    {
        result.degree--;
    }

    return result;
}

Polynomial poly_mul(Polynomial a, Polynomial b)
{
    Polynomial result;
    for (int i = 0; i <= MAX_DEGREE; i++)
        result.coeffs[i] = 0;

    for (int i = 0; i <= a.degree; i++)
    {
        for (int j = 0; j <= b.degree; j++)
        {
            int deg = i + j;
            if (deg <= MAX_DEGREE)
            {
                result.coeffs[deg] = add(result.coeffs[deg], mul(a.coeffs[i], b.coeffs[j]));
            }
        }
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

Polynomial poly_scalar_div(Polynomial p, f65537_element scalar)
{
    Polynomial result;
    for (int i = 0; i <= MAX_DEGREE; i++)
        result.coeffs[i] = 0;

    f65537_element inv_scalar = inverse(scalar);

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


    while (remainder.degree >= b.degree)
    {
        int deg_diff = remainder.degree - b.degree;

        // Compute division factor 
        f65537_element lead_rem = remainder.coeffs[remainder.degree];
        f65537_element lead_b = b.coeffs[b.degree];
        f65537_element factor = mul(lead_rem, inverse(lead_b));

     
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

        // Update remainder
        remainder = poly_sub(remainder, tmp);
    }

    *q = quotient;
    *r = remainder;
}

Polynomial poly_scalar_mul(Polynomial P, f65537_element scalar)
{
    Polynomial result;
    result.degree = P.degree;

    for (int i = 0; i <= P.degree; i++)
    {
        result.coeffs[i] = mul(P.coeffs[i], scalar);
    }

    // Set remaining coefficients to 0
    for (int i = P.degree + 1; i < MAX_DEGREE; i++)
    {
        result.coeffs[i] = 0;
    }

    // Adjusting degree in case leading coefficient becomes 0
    while (result.degree > 0 && result.coeffs[result.degree] == 0)
    {
        result.degree--;
    }

    return result;
}

uint32_t poly_eval(const Polynomial p, uint32_t x)
{
    uint32_t result = 0;
    uint32_t x_pow = 1;

    for (int i = 0; i <= p.degree; ++i)
    {
        uint32_t coeff = p.coeffs[i];  
        result = add(result,mul(coeff, x_pow));
        x_pow = mul(x_pow, x);
    }

    return result;
}
