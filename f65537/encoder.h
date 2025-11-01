#ifndef ENCODER_H
#define ENCODER_H

#include "f65537.h"

#define MODULUS 65537


void generate_eval_points(f65537_element *points, int n);
void encode(f65537_element *message, int k, f65537_element *eval_points, int n, f65537_element *codeword);


#endif // ENCODER_H
