#ifndef SOLVERS_H
#define SOLVERS_H

#include "matrix.h"

// Метод Гаусса без выбора ведущего элемента
Vector gaussNoPivot(const Matrix& A, const Vector& b);

// Метод Гаусса с частичным выбором по столбцу
Vector gaussPartialPivot(const Matrix& A, const Vector& b);

// LU-разложение (без перестановок)
void luDecomposition(const Matrix& A, Matrix& L, Matrix& U);

// Прямая подстановка Ly = b
Vector forwardSubstitution(const Matrix& L, const Vector& b);

// Обратная подстановка Ux = y
Vector backwardSubstitution(const Matrix& U, const Vector& y);

#endif