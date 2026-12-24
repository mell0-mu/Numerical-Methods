/*
ДЗ №7. Интерполяция по четырём точкам, вариант 12

Входные данные:
    Функция f(x) = sin(x) + x, два набора узлов и точка X*.

Результат:
    Для каждого набора выводим таблицу значений и коэффициенты многочленов
    Лагранжа и Ньютона. В точке X* сравниваем оба ответа с f(X*) и
    проверяем, укладывается ли ошибка в теоретическую оценку.

Условия:
    В каждом наборе четыре разных узла, первый узел равен нулю.
    В наборе а) шаг постоянный, поэтому используем конечные разности.
    В наборе б) шаг меняется, поэтому используем разделённые разности.

Пример исходных данных (заданы в программе):
    а) 0, π/6, π/3, π/2
    б) 0, π/6, 5π/12, π/2
    X* = π/4
*/

#include <algorithm>
#include <cmath>
#include <iomanip>
#include <iostream>
#include <limits>

using namespace std;

const double PI = acos(-1.0);
const double X = PI / 4;

double f(double x) {
    return sin(x) + x;
}

// Коэффициенты при произведениях (x - xj) по всем j, кроме i.
void lagrangeCoefficients(const double x[], const double y[], double c[]) {
    for (int i = 0; i < 4; ++i) {
        double denominator = 1;
        for (int j = 0; j < 4; ++j)
            if (j != i)
                denominator *= x[i] - x[j];
        c[i] = y[i] / denominator;
    }
}

double lagrange(double t, const double x[], const double c[]) {
    double sum = 0;
    for (int i = 0; i < 4; ++i) {
        double term = c[i];
        for (int j = 0; j < 4; ++j)
            if (j != i)
                term *= t - x[j];
        sum += term;
    }
    return sum;
}

void newtonCoefficients(const double x[], const double y[], bool uniform, double b[]) {
    double d[4][4] = {};
    for (int i = 0; i < 4; ++i)
        d[i][0] = y[i];

    // В столбце k храним разности порядка k.
    double h = x[1] - x[0];
    double scale = 1;
    b[0] = y[0];
    for (int k = 1; k <= 3; ++k) {
        for (int i = 0; i < 4 - k; ++i) {
            d[i][k] = d[i + 1][k - 1] - d[i][k - 1];
            if (!uniform)
                d[i][k] /= x[i + k] - x[i];
        }
        // Для равномерной сетки делим конечную разность на k! h^k.
        if (uniform)
            scale *= k * h;
        b[k] = d[0][k] / scale;
    }
}

double newton(double t, const double x[], const double b[]) {
    double sum = b[0], product = 1;
    for (int k = 1; k <= 3; ++k) {
        product *= t - x[k - 1];
        sum += b[k] * product;
    }
    return sum;
}

double errorBound(const double x[]) {
    // f^(4)(x) = sin(x), максимум модуля на [0, π/2] равен 1.
    double product = 1;
    for (int i = 0; i < 4; ++i)
        product *= X - x[i];
    return abs(product) / 24;
}

// В обоих наборах x0 = 0, поэтому все слагаемые после b[0] содержат x.
void printPolynomial(const double x[], const double b[]) {
    double a0 = b[0];
    double a1 = b[1] - x[1] * b[2] + x[1] * x[2] * b[3];
    double a2 = b[2] - (x[1] + x[2]) * b[3];
    double a3 = b[3];
    cout << "P(x) = " << a0 << showpos << " " << a1 << "x "
         << a2 << "x^2 " << a3 << "x^3" << noshowpos << endl;
}

bool solve(const double x[], bool uniform) {
    double y[4], c[4], b[4];
    for (int i = 0; i < 4; ++i)
        y[i] = f(x[i]);
    lagrangeCoefficients(x, y, c);
    newtonCoefficients(x, y, uniform, b);

    cout << (uniform ? "\nа) Конечные разности" : "\nб) Разделённые разности")
         << "\nL3(x) = сумма c[i] * произведение (x - x[j]) по j != i"
         << "\nN3(x) = b[0] + b[1](x-x0) + b[2](x-x0)(x-x1) + b[3](x-x0)(x-x1)(x-x2)\n";
    cout << fixed << setprecision(12) << "i" << setw(18) << "Xi" << setw(18) << "Yi"
         << setw(18) << "c[i]" << setw(18) << "b[i]" << '\n';

    double nodeL = 0, nodeN = 0;
    for (int i = 0; i < 4; ++i) {
        cout << i << setw(18) << x[i] << setw(18) << y[i]
             << setw(18) << c[i] << setw(18) << b[i] << '\n';
        nodeL = max(nodeL, abs(lagrange(x[i], x, c) - y[i]));
        nodeN = max(nodeN, abs(newton(x[i], x, b) - y[i]));
    }

    printPolynomial(x, b);

    double L = lagrange(X, x, c), N = newton(X, x, b);
    double exact = f(X);
    double eL = abs(exact - L);
    double eN = abs(exact - N);
    double bound = errorBound(x);
    cout << "X* = " << X << "\nf(X*) = " << exact
         << "\nL3(X*) = " << L << "\nN3(X*) = " << N
         << scientific << setprecision(10)
         << "\n|f - L3| = " << eL << "\n|f - N3| = " << eN
         << "\nОценка для обоих методов = " << bound
         << "\n|L3 - N3| в X* = " << abs(L - N)
         << "\nМаксимальные ошибки в узлах (L3, N3) = " << nodeL << ", " << nodeN << '\n';

    const double tol = 64 * numeric_limits<double>::epsilon();
    bool nodesMatch = nodeL <= tol && nodeN <= tol;
    bool methodsAgree = abs(L - N) <= tol;
    bool withinBound = eL <= bound && eN <= bound;
    bool ok = nodesMatch && methodsAgree && withinBound;
    cout << (ok ? "Проверки пройдены.\n" : "Ошибка проверки.\n");
    return ok;
}

int main() {
    const double a[] = {0, PI / 6, PI / 3, PI / 2};
    const double b[] = {0, PI / 6, 5 * PI / 12, PI / 2};
    bool okA = solve(a, true);
    bool okB = solve(b, false);
    return okA && okB ? 0 : 1;
}
