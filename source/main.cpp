#include "../headers/Matrix.h"
#include "../headers/Solver.h"
#include <iostream>
#include <iomanip>
#include <fstream>
#include <vector>
#include <ctime>

using namespace std;

void runExperiments() {
    ofstream out("results.txt");

    cout << "\n========================================" << endl;
    cout << "  Лабораторная работа: Метод Гаусса" << endl;
    cout << "  и LU-разложение (на DynamicArray)" << endl;
    cout << "  Замер времени: clock()" << endl;
    cout << "========================================\n" << endl;

    out << "РЕЗУЛЬТАТЫ ЛАБОРАТОРНОЙ РАБОТЫ\n";
    out << "Метод Гаусса и LU-разложение\n";
    out << "Замер времени: clock()\n";
    out << "=============================\n\n" << endl;

    // ===== ЭКСПЕРИМЕНТ 4.1 =====
    vector<int> sizes = {100, 200, 500};

    cout << "Эксперимент 4.1: Сравнение времени для одной системы\n";
    cout << string(80, '-') << endl;
    cout << left << setw(12) << "n"
         << setw(22) << "Гаусс без выбора(мс)"
         << setw(22) << "Гаусс с выбором(мс)"
         << setw(22) << "LU суммарно(мс)" << endl;
    cout << string(80, '-') << endl;

    out << "ЭКСПЕРИМЕНТ 4.1: Сравнение времени\n";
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

            // Гаусс без выбора (clock)
            clock_t start = clock();
            Vector x1 = gaussNoPivot(A, b);
            clock_t end = clock();
            double timeNoPivot = (double)(end - start) / CLOCKS_PER_SEC * 1000;

            // Гаусс с выбором (clock)
            start = clock();
            Vector x2 = gaussPartialPivot(A, b);
            end = clock();
            double timePivot = (double)(end - start) / CLOCKS_PER_SEC * 1000;

            // LU (clock)
            start = clock();
            Vector x3 = solveLU(A, b);
            end = clock();
            double timeLU = (double)(end - start) / CLOCKS_PER_SEC * 1000;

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
            out << n << "\tERROR\tERROR\tERROR\n";
        }
    }

    cout << endl;

    // ===== ЭКСПЕРИМЕНТ 4.2 =====
    cout << "\nЭксперимент 4.2: Множественные правые части (n = 500)\n";
    cout << string(80, '-') << endl;
    cout << left << setw(12) << "k"
         << setw(22) << "Гаусс суммарно(мс)"
         << setw(22) << "LU суммарно(мс)"
         << setw(22) << "Ускорение LU" << endl;
    cout << string(80, '-') << endl;

    out << "\nЭКСПЕРИМЕНТ 4.2: Множественные правые части (n = 500)\n";
    out << left << setw(12) << "k"
        << setw(22) << "Gauss_total_ms"
        << setw(22) << "LU_total_ms"
        << setw(22) << "Speedup" << endl;
    out << string(70, '-') << endl;

    Matrix A500 = generateRandomMatrix(500);
    vector<int> ks = {1, 10, 50, 100};

    for (int k : ks) {
        cout << "Тестирование k = " << k << "... " << flush;

        vector<Vector> allB;
        for (int i = 0; i < k; ++i) {
            allB.push_back(generateRandomRHS(500, i + 100));
        }

        // Метод Гаусса (clock)
        clock_t start = clock();
        for (const auto& b : allB) {
            Vector x = gaussPartialPivot(A500, b);
        }
        clock_t end = clock();
        double timeGauss = (double)(end - start) / CLOCKS_PER_SEC * 1000;

        // LU метод (clock)
        start = clock();
        vector<Vector> solutions = solveMultipleLU(A500, allB);
        end = clock();
        double timeLU = (double)(end - start) / CLOCKS_PER_SEC * 1000;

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

    // ===== ЭКСПЕРИМЕНТ 4.3 =====
    vector<int> hilbertSizes = {5, 10, 15};

    cout << "\nЭксперимент 4.3: Матрица Гильберта (плохо обусловленная)\n";
    cout << string(80, '-') << endl;
    cout << left << setw(8) << "n"
         << setw(28) << "Метод"
         << setw(22) << "Отн. погрешность"
         << setw(22) << "Невязка" << endl;
    cout << string(80, '-') << endl;

    out << "\nЭКСПЕРИМЕНТ 4.3: Матрица Гильберта\n";
    out << left << setw(8) << "n"
        << setw(28) << "Method"
        << setw(22) << "Relative_Error"
        << setw(22) << "Residual" << endl;
    out << string(70, '-') << endl;

    for (int n : hilbertSizes) {
        cout << "Тестирование Hilbert n = " << n << ":\n";

        Matrix H = hilbertMatrix(n);
        Vector x_true(n);
        for (int i = 0; i < n; ++i) x_true[i] = 1.0;

        Vector b(n);
        for (int i = 0; i < n; ++i) {
            double sum = 0.0;
            for (int j = 0; j < n; ++j) {
                sum += H[i][j] * x_true[j];
            }
            b[i] = sum;
        }

        // Гаусс без выбора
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
            out << n << "\tGauss_no_pivot\tFAILED\t" << e.what() << endl;
        }

        // Гаусс с выбором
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
            out << n << "\tGauss_pivot\tFAILED\t" << e.what() << endl;
        }

        // LU
        try {
            Vector x = solveLU(H, b);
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
            out << n << "\tLU\tFAILED\t" << e.what() << endl;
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