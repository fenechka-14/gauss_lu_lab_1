#ifndef MATRIX_H
#define MATRIX_H

#include "DynamicArray.h"

using Matrix = DynamicArray<DynamicArray<double>>;
using Vector = DynamicArray<double>;

Matrix generateRandomMatrix(int n, unsigned seed = 42);
Vector generateRandomRHS(int n, unsigned seed = 123);
Matrix hilbertMatrix(int n);

double vectorNorm(const Vector& v);
double residualNorm(const Matrix& A, const Vector& x, const Vector& b);
double relativeError(const Vector& x, const Vector& x_true);

void printMatrix(const Matrix& A);
void printVector(const Vector& v);

#endif