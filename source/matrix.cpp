#include "../headers/matrix.h"
#include <random>
#include <cmath>

Matrix generateRandomMatrix(int n, unsigned seed) {
    std::mt19937 rng(seed);
    std::uniform_real_distribution<double> dist(-1.0, 1.0);
    Matrix A(n, Vector(n));
    for (int i = 0; i < n; ++i) {
        for (int j = 0; j < n; ++j) {
            A[i][j] = dist(rng);
        }
    }
    return A;
}

Vector generateRandomRHS(int n, unsigned seed) {
    std::mt19937 rng(seed);
    std::uniform_real_distribution<double> dist(-1.0, 1.0);
    Vector b(n);
    for (int i = 0; i < n; ++i) {
        b[i] = dist(rng);
    }
    return b;
}

Matrix hilbertMatrix(int n) {
    Matrix H(n, Vector(n));
    for (int i = 0; i < n; ++i) {
        for (int j = 0; j < n; ++j) {
            H[i][j] = 1.0 / (i + j + 1);
        }
    }
    return H;
}

double vectorNorm(const Vector& v) {
    double sum = 0.0;
    for (double val : v) {
        sum += val * val;
    }
    return std::sqrt(sum);
}

double residualNorm(const Matrix& A, const Vector& x, const Vector& b) {
    int n = A.size();
    double sum = 0.0;
    for (int i = 0; i < n; ++i) {
        double Ax = 0.0;
        for (int j = 0; j < n; ++j) {
            Ax += A[i][j] * x[j];
        }
        double diff = Ax - b[i];
        sum += diff * diff;
    }
    return std::sqrt(sum);
}

double relativeError(const Vector& x, const Vector& x_true) {
    int n = x.size();
    double err = 0.0;
    double norm_true = 0.0;
    for (int i = 0; i < n; ++i) {
        err += (x[i] - x_true[i]) * (x[i] - x_true[i]);
        norm_true += x_true[i] * x_true[i];
    }
    return std::sqrt(err / norm_true);
}