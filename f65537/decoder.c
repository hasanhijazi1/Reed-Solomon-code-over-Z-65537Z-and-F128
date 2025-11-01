#include "decoder.h"


int symmetric_qary_channel(f65537_element *codeword, f65537_element *received, int NN, double p) {
    int number_errors = 0;
    for (int i = 0; i < NN; i++) {
        double r = (double)rand() / RAND_MAX;
        if (r < p) {
            // Introduce an error 
            f65537_element error;
            do {
                error = rand() % 65537;
            } while (error == codeword[i]);
            received[i] = error;
            number_errors++;
        } else {
            // No error
            received[i] = codeword[i];
        }
    }
    return number_errors;
}


Polynomial interpolation(f65537_element *codeword, f65537_element *eval_points, int n) //g(x)
{
    Polynomial li[n];
    f65537_element denominator[n];
    Polynomial numerator[n];

    // Step 1: Compute numerator of Lagrange basis polynomials
    for (int i = 0; i < n; i++)
    {
        poly_zero(&numerator[i]);
        numerator[i].coeffs[0] = 1;
        numerator[i].degree = 0;

        for (int j = 0; j < n; j++)
        {
            if (i == j)
                continue;

            Polynomial factor;
            poly_zero(&factor);
            factor.coeffs[0] = neg(eval_points[j]); 
            factor.coeffs[1] = 1;                 
            factor.degree = 1;

            numerator[i] = poly_mul(numerator[i], factor);
        }
    }

    // Step 2: Compute scalar denominators
    for (int i = 0; i < n; i++)
    {
        f65537_element denom = 1;
        for (int j = 0; j < n; j++)
        {
            if (i == j)
                continue;
            denom = mul(denom, sub(eval_points[i], eval_points[j]));
        }
        denominator[i] = denom;
    }

    // Step 3: Divide numerator by denominator (modular scalar division)
    for (int i = 0; i < n; i++)
    {
        li[i] = poly_scalar_div(numerator[i], denominator[i]); // uses modular inverse internally
    }

    // Step 4: Construct interpolated polynomial P(x)
    Polynomial P;
    poly_zero(&P);

    for (int i = 0; i < n; i++)
    {
        Polynomial term;
        poly_zero(&term);

        for (int j = 0; j <= li[i].degree; j++)
        {
            term.coeffs[j] = mul(codeword[i], li[i].coeffs[j]);
        }
        term.degree = li[i].degree;

        P = poly_add(P, term);
    }

    // Step 5: Fix degree of P
    for (int i = MAX_DEGREE - 1; i >= 0; i--)
    {
        if (P.coeffs[i] != 0)
        {
            P.degree = i;
            break;
        }
    }

    return P;
}

Polynomial build_evaluation_polynomial(f65537_element *eval_points, int n) // h(x)
{
    Polynomial h;
    h.degree = 0;
    for (int i = 0; i <= MAX_DEGREE; i++)
        h.coeffs[i] = 0;
    h.coeffs[0] = 1; // Polynomial "1"

    for (int i = 0; i < n; i++)
    {
        Polynomial factor;
        factor.degree = 1;
        for (int j = 0; j <= MAX_DEGREE; j++)
            factor.coeffs[j] = 0;
        factor.coeffs[0] = sub(0, eval_points[i]);
        factor.coeffs[1] = 1;

        h = poly_mul(h, factor);

        // Fix degree of h after multiplication
        h.degree = 0;
        for (int d = MAX_DEGREE; d >= 0; d--)
        {
            if (h.coeffs[d] != 0)
            {
                h.degree = d;
                break;
            }
        }
    }

    return h;
}



// Assumes global K is defined
void extended_euclidean(Polynomial h, Polynomial g, Polynomial *sigma, Polynomial *omega, int k, int t)
{
    //printf("\n===== Extended Euclidean Algorithm on (h, g) until deg(r_k) < K + t =====\n");

    Polynomial r0 = h, r1 = g, r2;
    Polynomial u0, u1, u2;
    Polynomial v0, v1, v2;
    Polynomial q;

    // Initialize u0 = 1, u1 = 0; v0 = 0, v1 = 1
    poly_zero(&u0); u0.coeffs[0] = 1; u0.degree = 0;
    poly_zero(&u1);
    poly_zero(&v0);
    poly_zero(&v1); v1.coeffs[0] = 1; v1.degree = 0;

    int step = 0;
    while (r1.degree >= k + t) {
        poly_div(r0, r1, &q, &r2);

        // #### help a lot for debugging ###

        // printf("\n[Step %d]\n", step);
        // printf("r0(x): "); print_polynomial(r0);
        // printf("r1(x): "); print_polynomial(r1);
        // printf("q(x):  "); print_polynomial(q);
        // printf("u0(x): "); print_polynomial(u0);
        // printf("u1(x): "); print_polynomial(u1);
        // printf("v0(x): "); print_polynomial(v0);
        // printf("v1(x): "); print_polynomial(v1);

        Polynomial tmp;

        // u2 = u0 - q * u1
        tmp = poly_mul(q, u1);
        u2 = poly_sub(u0, tmp);

        // v2 = v0 - q * v1
        tmp = poly_mul(q, v1);
        v2 = poly_sub(v0, tmp);

        // Shift
        r0 = r1;
        r1 = r2;
        u0 = u1;
        u1 = u2;
        v0 = v1;
        v1 = v2;

        step++;
    }

    *sigma = r1;
    *omega = v1;
}
