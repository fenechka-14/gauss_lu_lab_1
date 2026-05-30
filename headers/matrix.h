#ifndef MATRIX_H
#define MATRIX_H

#include <vector>

using Matrix = std::vector<std::vector<double>>;
using Vector = std::vector<double>;

// Генерация случайной матрицы
Matrix generateRandomMatrix(int n, unsigned seed = 42);

// Генерация случайной правой части
Vector generateRandomRHS(int n, unsigned seed = 123);

// Генерация матрицы Гильберта
Matrix hilbertMatrix(int n);

// Вычисление нормы вектора
double vectorNorm(const Vector& v);

// Вычисление невязки ||Ax - b||
double residualNorm(const Matrix& A, const Vector& x, const Vector& b);

// Вычисление относительной погрешности
double relativeError(const Vector& x, const Vector& x_true);

#endif