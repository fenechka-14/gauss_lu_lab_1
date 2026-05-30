#include "../headers/matrix.h"
#include "../headers/solvers.h"
#include <iostream>
#include <iomanip>
#include <fstream>
#include <chrono>

using namespace std;
using namespace chrono;

void runExperiments() {
    ofstream out("results.txt");

    cout << "\n========================================" << endl;
    cout << "  Лабораторная работа: Метод Гаусса" << endl;
    cout << "  и LU-разложение" << endl;
    cout << "========================================\n" << endl;

    out << "РЕЗУЛЬТАТЫ ЛАБОРАТОРНОЙ РАБОТЫ" << endl;
    out << "Метод Гаусса и LU-разложение" << endl;
    out << "=============================\n\n" << endl;

    // =========================================================
    // ЭКСПЕРИМЕНТ 4.1: Сравнение времени для одной системы
    // =========================================================
    vector<int> sizes = {100, 200, 500, 1000};

    cout << "Эксперимент 4.1: Сравнение времени для одной системы" << endl;
    cout << string(80, '-') << endl;
    cout << left << setw(12) << "n"
         << setw(22) << "Гаусс без выбора(мс)"
         << setw(22) << "Гаусс с выбором(мс)"
         << setw(22) << "LU суммарно(мс)" << endl;
    cout << string(80, '-') << endl;

    out << "ЭКСПЕРИМЕНТ 4.1: Сравнение времени для одной системы" << endl;
    out << left << setw(12) << "n"
        << setw(22) << "Gauss_no_pivot_ms"
        << setw(22) << "Gauss_pivot_ms"
        << setw(22) << "LU_total_ms" << endl;
    out << string(70, '-') << endl;

    for (int n : sizes) {
        try {
            cout << "Тестирование n = " << n << "... " << flush;

            Matrix A = generateRandomMatrix(n);
            Vector b = generateRandomRHS(n);
            Matrix L, U;

            // Гаусс без выбора
            auto start = high_resolution_clock::now();
            Vector x1 = gaussNoPivot(A, b);
            auto end = high_resolution_clock::now();
            double timeNoPivot = duration_cast<milliseconds>(end - start).count();

            // Гаусс с выбором
            start = high_resolution_clock::now();
            Vector x2 = gaussPartialPivot(A, b);
            end = high_resolution_clock::now();
            double timePivot = duration_cast<milliseconds>(end - start).count();

            // LU разложение + подстановки
            start = high_resolution_clock::now();
            luDecomposition(A, L, U);
            Vector y = forwardSubstitution(L, b);
            Vector x3 = backwardSubstitution(U, y);
            end = high_resolution_clock::now();
            double timeLU = duration_cast<milliseconds>(end - start).count();

            cout << "готово" << endl;

            cout << left << setw(12) << n
                 << setw(22) << timeNoPivot
                 << setw(22) << timePivot
                 << setw(22) << timeLU << endl;

            out << left << setw(12) << n
                << setw(22) << timeNoPivot
                << setw(22) << timePivot
                << setw(22) << timeLU << endl;

        } catch (const exception& e) {
            cout << "ошибка: " << e.what() << endl;
            out << left << setw(12) << n << "ERROR" << endl;
        }
    }

    cout << endl;
    out << endl;

    // =========================================================
    // ЭКСПЕРИМЕНТ 4.2: Множественные правые части
    // =========================================================
    cout << "\nЭксперимент 4.2: Множественные правые части (n = 500)" << endl;
    cout << string(80, '-') << endl;
    cout << left << setw(12) << "k"
         << setw(22) << "Гаусс суммарно(мс)"
         << setw(22) << "LU суммарно(мс)"
         << setw(22) << "Ускорение LU" << endl;
    cout << string(80, '-') << endl;

    out << "ЭКСПЕРИМЕНТ 4.2: Множественные правые части (n = 500)" << endl;
    out << left << setw(12) << "k"
        << setw(22) << "Gauss_total_ms"
        << setw(22) << "LU_total_ms"
        << setw(22) << "Speedup" << endl;
    out << string(70, '-') << endl;

    Matrix A500 = generateRandomMatrix(500);
    vector<int> ks = {1, 10, 50, 100};

    for (int k : ks) {
        cout << "Тестирование k = " << k << "... " << flush;

        // Генерация k правых частей
        vector<Vector> allB;
        for (int i = 0; i < k; ++i) {
            allB.push_back(generateRandomRHS(500, i + 100));
        }

        // Метод Гаусса (каждая система решается заново)
        auto start = high_resolution_clock::now();
        for (const auto& b : allB) {
            Vector x = gaussPartialPivot(A500, b);
        }
        auto end = high_resolution_clock::now();
        double timeGauss = duration_cast<milliseconds>(end - start).count();

        // LU метод (одно разложение + k подстановок)
        start = high_resolution_clock::now();
        Matrix L, U;
        luDecomposition(A500, L, U);
        for (const auto& b : allB) {
            Vector y = forwardSubstitution(L, b);
            Vector x = backwardSubstitution(U, y);
        }
        end = high_resolution_clock::now();
        double timeLU = duration_cast<milliseconds>(end - start).count();

        double speedup = (timeGauss > 0) ? (double)timeGauss / timeLU : 0;

        cout << "готово" << endl;

        cout << left << setw(12) << k
             << setw(22) << timeGauss
             << setw(22) << timeLU
             << setw(22) << fixed << setprecision(2) << speedup << "x" << endl;

        out << left << setw(12) << k
            << setw(22) << timeGauss
            << setw(22) << timeLU
            << setw(22) << fixed << setprecision(2) << speedup << endl;
    }

    cout << endl;
    out << endl;

    // =========================================================
    // ЭКСПЕРИМЕНТ 4.3: Матрица Гильберта (проверка точности)
    // =========================================================
    vector<int> hilbertSizes = {5, 10, 15};

    cout << "\nЭксперимент 4.3: Матрица Гильберта (плохо обусловленная)" << endl;
    cout << string(80, '-') << endl;
    cout << left << setw(8) << "n"
         << setw(28) << "Метод"
         << setw(22) << "Отн. погрешность"
         << setw(22) << "Невязка" << endl;
    cout << string(80, '-') << endl;

    out << "ЭКСПЕРИМЕНТ 4.3: Матрица Гильберта (плохо обусловленная)" << endl;
    out << left << setw(8) << "n"
        << setw(28) << "Method"
        << setw(22) << "Relative_Error"
        << setw(22) << "Residual" << endl;
    out << string(70, '-') << endl;

    for (int n : hilbertSizes) {
        cout << "Тестирование Hilbert n = " << n << ":" << endl;

        Matrix H = hilbertMatrix(n);
        Vector x_true(n, 1.0);

        // Вычисление правой части b = H * x_true
        Vector b(n);
        for (int i = 0; i < n; ++i) {
            double sum = 0.0;
            for (int j = 0; j < n; ++j) {
                sum += H[i][j] * x_true[j];
            }
            b[i] = sum;
        }

        // 1. Гаусс без выбора
        try {
            Vector x = gaussNoPivot(H, b);
            double relErr = relativeError(x, x_true);
            double resid = residualNorm(H, x, b);
            cout << left << setw(8) << n
                 << setw(28) << "Гаусс без выбора"
                 << setw(22) << scientific << setprecision(6) << relErr
                 << setw(22) << resid << endl;
            out << left << setw(8) << n
                << setw(28) << "Gauss_no_pivot"
                << setw(22) << relErr
                << setw(22) << resid << endl;
        } catch (const exception& e) {
            cout << left << setw(8) << n
                 << setw(28) << "Гаусс без выбора"
                 << setw(22) << "ОШИБКА"
                 << setw(22) << e.what() << endl;
            out << left << setw(8) << n
                << setw(28) << "Gauss_no_pivot"
                << setw(22) << "FAILED"
                << setw(22) << e.what() << endl;
        }

        // 2. Гаусс с выбором
        try {
            Vector x = gaussPartialPivot(H, b);
            double relErr = relativeError(x, x_true);
            double resid = residualNorm(H, x, b);
            cout << left << setw(8) << n
                 << setw(28) << "Гаусс с выбором"
                 << setw(22) << scientific << setprecision(6) << relErr
                 << setw(22) << resid << endl;
            out << left << setw(8) << n
                << setw(28) << "Gauss_pivot"
                << setw(22) << relErr
                << setw(22) << resid << endl;
        } catch (const exception& e) {
            cout << left << setw(8) << n
                 << setw(28) << "Гаусс с выбором"
                 << setw(22) << "ОШИБКА"
                 << setw(22) << e.what() << endl;
            out << left << setw(8) << n
                << setw(28) << "Gauss_pivot"
                << setw(22) << "FAILED"
                << setw(22) << e.what() << endl;
        }

        // 3. LU-разложение
        try {
            Matrix L, U;
            luDecomposition(H, L, U);
            Vector y = forwardSubstitution(L, b);
            Vector x = backwardSubstitution(U, y);
            double relErr = relativeError(x, x_true);
            double resid = residualNorm(H, x, b);
            cout << left << setw(8) << n
                 << setw(28) << "LU-разложение"
                 << setw(22) << scientific << setprecision(6) << relErr
                 << setw(22) << resid << endl;
            out << left << setw(8) << n
                << setw(28) << "LU"
                << setw(22) << relErr
                << setw(22) << resid << endl;
        } catch (const exception& e) {
            cout << left << setw(8) << n
                 << setw(28) << "LU-разложение"
                 << setw(22) << "ОШИБКА"
                 << setw(22) << e.what() << endl;
            out << left << setw(8) << n
                << setw(28) << "LU"
                << setw(22) << "FAILED"
                << setw(22) << e.what() << endl;
        }

        cout << string(80, '-') << endl;
        out << string(70, '-') << endl;
    }

    out.close();

    cout << "\n========================================" << endl;
    cout << "Результаты сохранены в файл results.txt" << endl;
    cout << "========================================" << endl;
}

int main() {
    try {
        runExperiments();
    } catch (const exception& e) {
        cerr << "Критическая ошибка: " << e.what() << endl;
        return 1;
    }
    return 0;
}