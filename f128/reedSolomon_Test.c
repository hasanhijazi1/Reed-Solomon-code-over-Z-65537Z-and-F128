#include "f128.h"
#include "encoder.h"
#include "decoder.h"
#include "poly_operations.h"

#include <string.h>
#include <time.h>

void test_RS(double p)
{
    f128_element message[K];
    f128_element eval_points[N];
    f128_element codeword[N];
    f128_element received[N];
    int T = (N - K) / 2; // Number of correctable errors

    printf("\n=============================================================\n");
    printf("Reed–Solomon Test over F128\n");
    printf("Parameters: K = %d, N = %d, p = %.2f (error probability)\n", K, N, p);
    printf("=============================================================\n");

    // Step 1: Generate a random message
    printf("\n[1] Generating random message (%d symbols):\n", K);
    for (int i = 0; i < K; i++) {
        message[i] = rand() % MODULUS;
        printf("%5d ", message[i]);
    }
    printf("\n");

    // Step 2: Generate evaluation points
    printf("\n[2] Generating evaluation points (%d points):\n", N);
    generate_eval_points(eval_points, N);
    for (int i = 0; i < N; i++) {
        printf("%5d ", eval_points[i]);
    }
    printf("\n");

    // Step 3: Encode the message
    printf("\n[3] Encoding message into codeword:\n");
    encode(message, K, eval_points, N, codeword);
    for (int i = 0; i < N; i++) {
        printf("%5d ", codeword[i]);
    }
    printf("\n");

    // Step 4: Simulate transmission with errors
    printf("\n[4] Transmitting over symmetric q-ary channel (p = %.2f):\n", p);
    int number_errors = symmetric_qary_channel(codeword, received, N, p);
    printf("   Introduced %d errors (max correctable T = %d)\n", number_errors, T);
    printf("Received word:\n");
    for (int i = 0; i < N; i++) {
        printf("%5d ", received[i]);
    }
    printf("\n");

    // Step 5: Interpolate to find g(x)
    printf("\n[5] Interpolating g(x) from received points:\n");
    Polynomial g = interpolation(received, eval_points, N);
    print_polynomial(g);

    // Step 6: Build evaluation polynomial h(x)
    printf("\n[6] Building evaluation polynomial h(x):\n");
    Polynomial h = build_evaluation_polynomial(eval_points, N);
    print_polynomial(h);

    // Step 7: Run Extended Euclidean Algorithm
    printf("\n[7] Running Extended Euclidean Algorithm on (h, g):\n");
    Polynomial sigma, omega;
    extended_euclidean(h, g, &sigma, &omega, K, T);
    printf("Error Locator Polynomial sigma(x): ");
    print_polynomial(sigma);
    printf("Error Evaluator Polynomial omega(x): ");
    print_polynomial(omega);

    // Step 8: Decode message
    printf("\n[8] Recovering message from sigma(x) and omega(x):\n");
    Polynomial qq, rr;
    poly_zero(&qq);
    poly_zero(&rr);

    if (omega.degree == 0) {
        qq = poly_scalar_div(sigma, omega.coeffs[0]);
    } else {
        poly_div(sigma, omega, &qq, &rr);
    }

    printf("Decoded polynomial q(x): ");
    print_polynomial(qq);

    printf("\n[9] Decoded message coefficients:\n");
    for (int i = 0; i < K; i++) {
        printf("%5d ", qq.coeffs[i]);
    }
    printf("\n");

    // Step 9: Compare with original message
    int success = 1;
    for (int i = 0; i < K; i++) {
        if (qq.coeffs[i] != message[i]) {
            success = 0;
            printf("Mismatch at index %d: expected %d, got %d\n",
                   i, message[i], qq.coeffs[i]);
        }
    }

    // Step 10: Display result
    printf("\n[10] Test result:\n");
    if (success) {
        printf("Test passed: decoded message matches original (errors ≤ T).\n");
    } else if (number_errors > T) {
        printf("Test passed: %d errors introduced (> T = %d). Mismatch is expected.\n",
               number_errors, T);
        printf("Reed–Solomon(N = %d, K = %d) can correct at most %d symbol errors.\n",
               N, K, T);
    } else {
        printf("Test failed: %d errors (≤ T = %d) but decoded message differs from original.\n",
               number_errors, T);
    }

    printf("-------------------------------------------------------------\n");
}

int main(void)
{
    srand((unsigned int) time(NULL));

    double p = 0.3; // probability of symbol error
    test_RS(p);

    printf("\nAll tests completed.\n\n");
    return 0;
}
