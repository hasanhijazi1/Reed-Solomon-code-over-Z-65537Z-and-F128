
#include "encoder.h"


// Generate n=N fixed distinct points in Z/MODULUS Z
void generate_eval_points(f65537_element *points, int n) {
    for (int i = 0; i < n; i++) {
        points[i] = (f65537_element)i; // points = 0, 1, 2, ..., n-1
    }
}

// Encode message (length k) into codeword (length n) using given eval points
void encode(f65537_element *message, int k, f65537_element *eval_points, int n, f65537_element *codeword) {
    for (int i = 0; i < n; i++) {
        f65537_element xi = eval_points[i];
        f65537_element y = 0;
        f65537_element power_of_x = 1;

        for (int j = 0; j < k; j++) {
            y = add(y, mul(message[j], power_of_x));
            power_of_x = mul(power_of_x, xi);
        }

        codeword[i] = y;
    }
}
