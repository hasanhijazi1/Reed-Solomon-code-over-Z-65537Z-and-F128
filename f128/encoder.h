#ifndef ENCODER_H
#define ENCODER_H

#include "f128.h"



void generate_eval_points(f128_element *points, int n);
void encode(f128_element *message, int k, f128_element *eval_points, int n, f128_element *codeword);


#endif // ENCODER_H
