#ifndef POLY_OPERATIONS_H
#define POLY_OPERATIONS_H

#include "f128.h"
#include <stdbool.h>

#define N 16
#define K 4
#define MAX_DEGREE N  // if n = 5 then h(x) is of degree 5 ( and have 5 + 1 coeffs)

typedef struct
{
    f128_element coeffs[MAX_DEGREE + 1]; 
    int degree;
} Polynomial;



void print_polynomial(Polynomial P);
f128_element poly_eval(const Polynomial p, f128_element x);
Polynomial poly_mul(Polynomial a, Polynomial b);
Polynomial poly_scalar_div(Polynomial p, f128_element scalar);
Polynomial poly_add(Polynomial a, Polynomial b);
Polynomial poly_sub(Polynomial a, Polynomial b);
void poly_div(Polynomial a, Polynomial b, Polynomial *q, Polynomial *r);
void poly_zero(Polynomial *p);
Polynomial poly_scalar_mul(Polynomial P, f128_element scalar);
void poly_trim(Polynomial *p);
bool poly_equal(Polynomial *a, Polynomial *b);

#endif // POLY_OPERATIONS_H
