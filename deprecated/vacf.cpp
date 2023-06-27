#define _USE_MATH_DEFINES

#include <iostream>
#include <cmath>
#include <vector>
#include </Users/mel/Desktop/vscode_libraries/vcpkg/packages/fftw3_x86-windows/include/fftw3.h> //gotta fix this some time lol
//#include "globals.h"
#include "vacf.h"

std::vector<double> vacf_fft(const std::vector<std::vector<std::vector<double>>>& dat) {
    // Get the dimensions of the input data
    int timesteps = dat.size();
    int n_particles = dat[0].size();
    int v_dims = dat[0][0].size();

    // Define the window size for the Hanning window
    int window_size = timesteps / 2;

    // Allocate memory for the Hanning window
    std::vector<double> window(window_size);
    for (int i = 0; i < window_size; i++) {
        window[i] = 0.5 * (1 - std::cos(2 * M_PI * i / (window_size - 1)));
    }

    // Apply the Hanning window to the input data
    std::vector<std::vector<std::vector<double>>> dat_windowed(window_size, std::vector<std::vector<double>>(n_particles, std::vector<double>(v_dims)));
    for (int i = 0; i < window_size; i++) {
        for (int j = 0; j < n_particles; j++) {
            for (int k = 0; k < v_dims; k++) {
                dat_windowed[i][j][k] = dat[i][j][k] * window[i];
            }
        }
    }

    // Perform the FFT using FFTW
    std::vector<std::vector<std::vector<double>>> fft_result(window_size, std::vector<std::vector<double>>(n_particles, std::vector<double>(v_dims)));
    fftw_complex* in = (fftw_complex*)fftw_malloc(sizeof(fftw_complex) * window_size);
    fftw_complex* out = (fftw_complex*)fftw_malloc(sizeof(fftw_complex) * window_size);
    fftw_plan p = fftw_plan_dft_1d(window_size, in, out, FFTW_FORWARD, FFTW_ESTIMATE);

    for (int j = 0; j < n_particles; j++) {
        for (int k = 0; k < v_dims; k++) {
            for (int i = 0; i < window_size; i++) {
                in[i][0] = dat_windowed[i][j][k];
                in[i][1] = 0.0;
            }
            fftw_execute_dft(p, in, out);
            for (int i = 0; i < window_size; i++) {
                fft_result[i][j][k] = out[i][0];
            }
        }
    }

    // Compute the Power Spectral Density (PSD)
    std::vector<std::vector<std::vector<double>>> psd(window_size, std::vector<std::vector<double>>(n_particles, std::vector<double>(v_dims)));
    for (int i = 0; i < window_size; i++) {
        for (int j = 0; j < n_particles; j++) {
            for (int k = 0; k < v_dims; k++) {
                psd[i][j][k] = fft_result[i][j][k] * fft_result[i][j][k];
            }
        }
    }

    // Perform the inverse FFT to obtain the VACF
    std::vector<std::vector<std::vector<double>>> vacf_result(window_size, std::vector<std::vector<double>>(n_particles, std::vector<double>(v_dims)));
    fftw_plan inv_p = fftw_plan_dft_1d(window_size, in, out, FFTW_BACKWARD, FFTW_ESTIMATE);

    for (int j = 0; j < n_particles; j++) {
        for (int k = 0; k < v_dims; k++) {
            for (int i = 0; i < window_size; i++) {
                in[i][0] = psd[i][j][k];
                in[i][1] = 0.0;
            }
            fftw_execute_dft(inv_p, in, out);
            for (int i = 0; i < window_size; i++) {
                vacf_result[i][j][k] = out[i][0] / window_size;
            }
        }
    }

    // Compute the mean of the VACF over particles and dimensions
    std::vector<double> VACF(window_size, 0.0);
    for (int i = 0; i < window_size; i++) {
        for (int j = 0; j < n_particles; j++) {
            for (int k = 0; k < v_dims; k++) {
                VACF[i] += vacf_result[i][j][k];
            }
        }
        VACF[i] /= (n_particles * v_dims);
    }

    // Clean up FFTW plans and allocated memory
    fftw_destroy_plan(p);
    fftw_destroy_plan(inv_p);
    fftw_free(in);
    fftw_free(out);

    return VACF; // 1D vector
}
