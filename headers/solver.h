#ifndef SOLVER_H
#define SOLVER_H

#include "Matrix.h"
#include <vector>

Vector gaussNoPivot(const Matrix& A, const Vector& b);
Vector gaussPartialPivot(const Matrix& A, const Vector& b);
void luDecomposition(const Matrix& A, Matrix& L, Matrix& U);
Vector forwardSubstitution(const Matrix& L, const Vector& b);
Vector backwardSubstitution(const Matrix& U, const Vector& y);
Vector solveLU(const Matrix& A, const Vector& b);
std::vector<Vector> solveMultipleLU(const Matrix& A, const std::vector<Vector>& allB);

#endif