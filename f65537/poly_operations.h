#ifndef POLY_OPERATIONS_H
#define POLY_OPERATIONS_H

#include "f65537.h"

#define N 12
#define K 4
#define MAX_DEGREE N  // if n = 5 then h(x) is of degree 5 ( and have 5 + 1 coeffs)

typedef struct
{
    f65537_element coeffs[MAX_DEGREE + 1]; 
    int degree;
} Polynomial;



void print_polynomial(Polynomial P);
uint32_t poly_eval(const Polynomial p, uint32_t x);
Polynomial poly_mul(Polynomial a, Polynomial b);
Polynomial poly_scalar_div(Polynomial p, f65537_element scalar);
Polynomial poly_add(Polynomial a, Polynomial b);
Polynomial poly_sub(Polynomial a, Polynomial b);
void poly_div(Polynomial a, Polynomial b, Polynomial *q, Polynomial *r);
void poly_zero(Polynomial *p);
Polynomial poly_scalar_mul(Polynomial P, f65537_element scalar);

#endif // POLY_OPERATIONS_H
