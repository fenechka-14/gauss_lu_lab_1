#include "../headers/Solver.h"
#include <cmath>
#include <stdexcept>

Vector gaussNoPivot(const Matrix& A, const Vector& b) {
    int n = A.GetSize();
    Matrix Aug = A;
    Vector rhs = b;

    for (int i = 0; i < n; ++i) {
        if (std::fabs(Aug[i][i]) < 1e-12) {
            throw std::runtime_error("Нулевой ведущий элемент");
        }
        for (int j = i + 1; j < n; ++j) {
            double factor = Aug[j][i] / Aug[i][i];
            for (int k = i; k < n; ++k) {
                Aug[j][k] -= factor * Aug[i][k];
            }
            rhs[j] -= factor * rhs[i];
        }
    }

    Vector x(n);
    for (int i = n - 1; i >= 0; --i) {
        double sum = 0.0;
        for (int j = i + 1; j < n; ++j) {
            sum += Aug[i][j] * x[j];
        }
        x[i] = (rhs[i] - sum) / Aug[i][i];
    }
    return x;
}

Vector gaussPartialPivot(const Matrix& A, const Vector& b) {
    int n = A.GetSize();
    Matrix Aug = A;
    Vector rhs = b;

    for (int i = 0; i < n; ++i) {
        int pivotRow = i;
        double maxVal = std::fabs(Aug[i][i]);
        for (int k = i + 1; k < n; ++k) {
            if (std::fabs(Aug[k][i]) > maxVal) {
                maxVal = std::fabs(Aug[k][i]);
                pivotRow = k;
            }
        }
        if (maxVal < 1e-12) throw std::runtime_error("Матрица вырождена");

        if (pivotRow != i) {
            for (int k = 0; k < n; ++k) {
                std::swap(Aug[i][k], Aug[pivotRow][k]);
            }
            std::swap(rhs[i], rhs[pivotRow]);
        }

        for (int j = i + 1; j < n; ++j) {
            double factor = Aug[j][i] / Aug[i][i];
            for (int k = i; k < n; ++k) {
                Aug[j][k] -= factor * Aug[i][k];
            }
            rhs[j] -= factor * rhs[i];
        }
    }

    Vector x(n);
    for (int i = n - 1; i >= 0; --i) {
        double sum = 0.0;
        for (int j = i + 1; j < n; ++j) {
            sum += Aug[i][j] * x[j];
        }
        x[i] = (rhs[i] - sum) / Aug[i][i];
    }
    return x;
}

void luDecomposition(const Matrix& A, Matrix& L, Matrix& U) {
    int n = A.GetSize();
    L = Matrix(n);
    U = Matrix(n);

    for (int i = 0; i < n; ++i) {
        L[i] = Vector(n);
        U[i] = Vector(n);
        L[i][i] = 1.0;
    }

    for (int i = 0; i < n; ++i) {
        for (int j = i; j < n; ++j) {
            double sum = 0.0;
            for (int k = 0; k < i; ++k) {
                sum += L[i][k] * U[k][j];
            }
            U[i][j] = A[i][j] - sum;
        }
        for (int j = i + 1; j < n; ++j) {
            double sum = 0.0;
            for (int k = 0; k < i; ++k) {
                sum += L[j][k] * U[k][i];
            }
            if (std::fabs(U[i][i]) < 1e-12) {
                throw std::runtime_error("Нулевой диагональный элемент в LU");
            }
            L[j][i] = (A[j][i] - sum) / U[i][i];
        }
    }
}

Vector forwardSubstitution(const Matrix& L, const Vector& b) {
    int n = L.GetSize();
    Vector y(n);
    for (int i = 0; i < n; ++i) {
        double sum = 0.0;
        for (int j = 0; j < i; ++j) {
            sum += L[i][j] * y[j];
        }
        y[i] = b[i] - sum;
    }
    return y;
}

Vector backwardSubstitution(const Matrix& U, const Vector& y) {
    int n = U.GetSize();
    Vector x(n);
    for (int i = n - 1; i >= 0; --i) {
        double sum = 0.0;
        for (int j = i + 1; j < n; ++j) {
            sum += U[i][j] * x[j];
        }
        if (std::fabs(U[i][i]) < 1e-12) {
            throw std::runtime_error("U имеет нулевой диагональный элемент");
        }
        x[i] = (y[i] - sum) / U[i][i];
    }
    return x;
}

Vector solveLU(const Matrix& A, const Vector& b) {
    Matrix L, U;
    luDecomposition(A, L, U);
    Vector y = forwardSubstitution(L, b);
    return backwardSubstitution(U, y);
}

std::vector<Vector> solveMultipleLU(const Matrix& A, const std::vector<Vector>& allB) {
    Matrix L, U;
    luDecomposition(A, L, U);

    std::vector<Vector> solutions;
    for (const auto& b : allB) {
        Vector y = forwardSubstitution(L, b);
        solutions.push_back(backwardSubstitution(U, y));
    }
    return solutions;
}