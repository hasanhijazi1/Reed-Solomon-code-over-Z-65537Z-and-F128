#include "f65537.h"
#include "encoder.h"
#include "decoder.h"
#include "poly_operations.h"
#include <time.h>

#define T ((N - K) / 2)
#define NUM_TESTS 100


// Simulation function
void simulation(double p,  FILE *ipf) {
    int total_correct_symbols = 0;
    int total_symbols = NUM_TESTS * K;

    f65537_element eval_points[N];
    generate_eval_points(eval_points, N);

    for (int test = 0; test < NUM_TESTS; test++) {
        f65537_element message[K];
        f65537_element codeword[N];
        f65537_element received[N];

        // Generate random message
        for (int i = 0; i < K; i++) {
            message[i] = rand() % 65537;
        }

        // Encode the message
        encode(message, K, eval_points, N, codeword);

        // Transmit over noisy channel
        symmetric_qary_channel(codeword, received, N, p);

        // Decode the received codeword
        Polynomial g = interpolation(received, eval_points, N);
        Polynomial h = build_evaluation_polynomial(eval_points, N);
        Polynomial sigma, omega;
        extended_euclidean(h, g, &sigma, &omega, K,T);

        Polynomial qq, rr;
        poly_zero(&qq);
        poly_zero(&rr);
        if (omega.degree == 0) {
            qq = poly_scalar_div(sigma, omega.coeffs[0]);
        } else {
            poly_div(sigma, omega, &qq, &rr);
        }

        // Compare decoded message with original
        for (int i = 0; i < K; i++) {
            if (qq.coeffs[i] == message[i]) {
                total_correct_symbols++;
            }
        }
    }

    double avg_correct = ((double)total_correct_symbols / total_symbols) * 100.0;
    printf("Error rate p = %.2f: Percentage of correctly decoded symbols = %.2f%%\n", p, avg_correct);

    fprintf(ipf, "%.2f,%.2f\n", p, avg_correct);

}

int main() {
    srand(time(NULL));  

    FILE *ipf = fopen("Simulation_data.csv", "w");
    if (ipf == NULL) {
        perror("Error opening file");
        return -1;
    }

    printf("Simulation Reed-Solomon Decoder with K = %d, N = %d and NUM_TEST=%d\n", K, N, NUM_TESTS);


    fprintf(ipf, "p,correct_percentage\n");

    for (double p = 0.0; p <= 1; p += 0.05) {
        simulation(p, ipf);
    }
       // Close the file
       fclose(ipf);

    return 0;
}

