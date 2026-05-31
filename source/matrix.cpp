#include "../headers/Matrix.h"
#include <random>
#include <cmath>
#include <iostream>
#include <iomanip>

Matrix generateRandomMatrix(int n, unsigned seed) {
    std::mt19937 rng(seed);
    std::uniform_real_distribution<double> dist(-1.0, 1.0);
    Matrix A(n);
    for (int i = 0; i < n; ++i) {
        A[i] = Vector(n);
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
    Matrix H(n);
    for (int i = 0; i < n; ++i) {
        H[i] = Vector(n);
        for (int j = 0; j < n; ++j) {
            H[i][j] = 1.0 / (i + j + 1);
        }
    }
    return H;
}

double vectorNorm(const Vector& v) {
    double sum = 0.0;
    for (int i = 0; i < v.GetSize(); ++i) {
        sum += v[i] * v[i];
    }
    return std::sqrt(sum);
}

double residualNorm(const Matrix& A, const Vector& x, const Vector& b) {
    int n = A.GetSize();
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
    int n = x.GetSize();
    double err = 0.0, norm_true = 0.0;
    for (int i = 0; i < n; ++i) {
        err += (x[i] - x_true[i]) * (x[i] - x_true[i]);
        norm_true += x_true[i] * x_true[i];
    }
    return std::sqrt(err / norm_true);
}

void printMatrix(const Matrix& A) {
    int n = A.GetSize();
    for (int i = 0; i < n; ++i) {
        for (int j = 0; j < n; ++j) {
            std::cout << std::setw(10) << A[i][j] << " ";
        }
        std::cout << std::endl;
    }
}

void printVector(const Vector& v) {
    int n = v.GetSize();
    for (int i = 0; i < n; ++i) {
        std::cout << std::setw(10) << v[i] << " ";
    }
    std::cout << std::endl;
}