#ifndef DECODER_H
#define DECODER_H



#include "f65537.h"
#include "poly_operations.h"



int symmetric_qary_channel(f65537_element *codeword, f65537_element *received, int NN, double p);
Polynomial interpolation(f65537_element *codeword, f65537_element *eval_points, int n);
Polynomial build_evaluation_polynomial(f65537_element *eval_points, int n);
void extended_euclidean(Polynomial g, Polynomial h, Polynomial *sigma, Polynomial *omega,int k,  int max_error_degree);
void find_error_positions(Polynomial sigma, f65537_element *eval_points, int n);
#endif
