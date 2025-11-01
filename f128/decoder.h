#ifndef DECODER_H
#define DECODER_H



#include "f128.h"
#include "poly_operations.h"
#include <stdbool.h>


int symmetric_qary_channel(f128_element *codeword, f128_element *received, int NN, double p);
Polynomial interpolation(f128_element *codeword, f128_element *eval_points, int n);
Polynomial build_evaluation_polynomial(f128_element *eval_points, int n);
void extended_euclidean(Polynomial g, Polynomial h, Polynomial *sigma, Polynomial *omega,int k,  int max_error_degree);
void find_error_positions(Polynomial sigma, f128_element *eval_points, int n);
bool poly_is_zero(Polynomial *p);
#endif
