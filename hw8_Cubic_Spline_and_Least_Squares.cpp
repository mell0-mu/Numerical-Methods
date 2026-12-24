/*
ДЗ №8. Кубический сплайн и метод наименьших квадратов, вариант 12

Входные данные:
    Две таблицы. По первой строим сплайн, по второй подбираем прямую и параболу.

Результат:
    3.2. Коэффициенты четырёх участков сплайна и значение в точке X*.
    3.3. Коэффициенты двух многочленов, суммы квадратов ошибок и общий график.

Условия:
    В узлах сплайна совпадают значения и первые две производные.
    На концах вторая производная равна нулю.
    Для МНК лучшим считаем приближение с меньшей суммой квадратов ошибок.

Пример исходных данных (заданы в программе):
    3.2. x = {0, 0.5, 1, 1.5, 2}, X* = 0.8
         f = {0, 0.97943, 1.8415, 2.4975, 2.9093}
    3.3. x = {-1, 0, 1, 2, 3, 4}
         y = {-1.8415, 0, 1.8415, 2.9093, 3.1411, 3.2432}
*/

#include <algorithm>
#include <cmath>
#include <iomanip>
#include <iostream>
#include <stdexcept>
#include <vector>
#include <matplot/matplot.h>

using namespace std;

// Узлы нумеруем с нуля. На участке i отсчитываем t от x[i].
double splineValue(double a, double b, double c, double d, double t) {
    return a + b*t + c*t*t + d*t*t*t;
}

void sweep(const double h[], const double f[], double c[]) {
    double alpha[4] = {}, beta[4] = {};
    c[0] = c[4] = 0;

    // Прямой ход. В каждой строке оставляем c[i] = alpha[i]*c[i+1] + beta[i].
    for (int i = 1; i <= 3; ++i) {
        double left = h[i-1];
        double middle = 2 * (h[i-1] + h[i]);
        double right = h[i];
        double rhs = 3 * ((f[i+1] - f[i]) / right - (f[i] - f[i-1]) / left);

        double denominator = middle + left * alpha[i-1];
        alpha[i] = -right / denominator;
        beta[i] = (rhs - left * beta[i-1]) / denominator;
    }

    // Обратный ход.
    for (int i = 3; i >= 1; --i)
        c[i] = alpha[i] * c[i+1] + beta[i];
}

void cubicSpline() {
    const double x[] = {0, 0.5, 1, 1.5, 2};
    const double f[] = {0, 0.97943, 1.8415, 2.4975, 2.9093};
    const double X = 0.8;
    double h[4], a[4], b[4], c[5], d[4];

    for (int i = 0; i < 4; ++i)
        h[i] = x[i+1] - x[i];
    sweep(h, f, c);

    cout << "3.2. S(x) = a + b*t + c*t^2 + d*t^3, t = x - x[i]\n";
    cout << "   x[i]  x[i+1]" << setw(16) << "a" << setw(16) << "b"
         << setw(16) << "c" << setw(16) << "d" << '\n';
    double value = 0;
    for (int i = 0; i < 4; ++i) {
        a[i] = f[i];
        b[i] = (f[i+1] - f[i]) / h[i] - h[i] * (2*c[i] + c[i+1]) / 3;
        d[i] = (c[i+1] - c[i]) / (3*h[i]);

        cout << fixed << setprecision(1) << setw(7) << x[i] << setw(8) << x[i+1]
             << setprecision(10) << setw(16) << a[i] << setw(16) << b[i]
             << setw(16) << c[i] << setw(16) << d[i] << '\n';
        if (x[i] <= X && X <= x[i+1])
            value = splineValue(a[i], b[i], c[i], d[i], X - x[i]);
    }
    cout << "S(0.8) = " << value << '\n';

    double nodes = 0, first = 0, second = 0;
    for (int i = 0; i < 4; ++i) {
        double t = h[i];
        double end = splineValue(a[i], b[i], c[i], d[i], t);
        nodes = max(nodes, abs(a[i] - f[i]));
        nodes = max(nodes, abs(end - f[i+1]));
        if (i < 3) {
            double slope = b[i] + 2*c[i]*t + 3*d[i]*t*t;
            double curvature = 2*c[i] + 6*d[i]*t;
            first = max(first, abs(slope - b[i+1]));
            second = max(second, abs(curvature - 2*c[i+1]));
        }
    }
    double boundaries = max(abs(2*c[0]), abs(2*c[3] + 6*d[3]*h[3]));
    cout << scientific << setprecision(3) << "Ошибка в узлах = " << nodes
         << "\nМаксимальные скачки S' и S'' = " << first << ", " << second
         << "\nМаксимум |S''| на концах = " << boundaries << '\n';
    if (max({nodes, first, second, boundaries}) > 1e-12)
        throw runtime_error("Сплайн не прошёл проверку");
}

// В методе Зейделя сразу используем уже обновлённые коэффициенты.
void seidel(double matrix[][3], const double rhs[], int n, double a[]) {
    for (int step = 0; step < 10000; ++step) {
        double change = 0;
        for (int i = 0; i < n; ++i) {
            double sum = rhs[i];
            for (int j = 0; j < n; ++j)
                if (j != i)
                    sum -= matrix[i][j] * a[j];
            double next = sum / matrix[i][i];
            change = max(change, abs(next - a[i]));
            a[i] = next;
        }
        if (change < 1e-14)
            return;
    }
    throw runtime_error("Метод Зейделя не сошёлся");
}

double polynomial(const double a[], double x) {
    return a[0] + a[1]*x + a[2]*x*x;
}

double fit(const vector<double>& x, const vector<double>& y, int degree, double a[]) {
    double s[5] = {}, t[3] = {};
    for (size_t i = 0; i < x.size(); ++i) {
        double power = 1;
        for (int k = 0; k <= 2*degree; ++k) {
            s[k] += power;
            if (k <= degree)
                t[k] += power * y[i];
            power *= x[i];
        }
    }

    // В строке i нормальной системы стоят суммы s[i+j], справа t[i].
    int n = degree + 1;
    double matrix[3][3] = {};
    for (int i = 0; i < n; ++i)
        for (int j = 0; j < n; ++j)
            matrix[i][j] = s[i+j];
    seidel(matrix, t, n, a);

    double phi = 0, residual[3] = {};
    for (size_t i = 0; i < x.size(); ++i) {
        double error = polynomial(a, x[i]) - y[i];
        phi += error * error;
        // В точке минимума суммы ошибок с весами 1, x, ... равны нулю.
        for (int k = 0; k <= degree; ++k)
            residual[k] += error * pow(x[i], k);
    }
    double maxResidual = 0;
    for (int k = 0; k <= degree; ++k)
        maxResidual = max(maxResidual, abs(residual[k]));

    cout << fixed << setprecision(10) << "P" << degree << "(x) = " << a[0]
         << showpos << " " << a[1] << "x";
    if (degree == 2)
        cout << " " << a[2] << "x^2";
    cout << noshowpos << "\nФ = " << phi << scientific << setprecision(3)
         << "\nМаксимальная невязка системы = " << maxResidual << '\n';
    if (maxResidual > 1e-10)
        throw runtime_error("Проверьте решение нормальной системы");
    return phi;
}

void leastSquares() {
    const vector<double> x = {-1, 0, 1, 2, 3, 4};
    const vector<double> y = {-1.8415, 0, 1.8415, 2.9093, 3.1411, 3.2432};
    double line[3] = {}, parabola[3] = {};
    cout << "\n3.3. Метод наименьших квадратов\n";
    double phi1 = fit(x, y, 1, line);
    double phi2 = fit(x, y, 2, parabola);
    if (phi2 > phi1)
        throw runtime_error("Добавление члена x^2 увеличило ошибку");
    cout << fixed << setprecision(2) << "Уменьшение суммы квадратов ошибок у P2 = "
         << 100 * (phi1 - phi2) / phi1 << "%" << endl;

    using namespace matplot;
    auto fig = figure(true);
    vector<double> gridX = linspace(x.front(), x.back(), 301);
    vector<double> p1, p2;
    for (double u : gridX) {
        p1.push_back(polynomial(line, u));
        p2.push_back(polynomial(parabola, u));
    }
    plot(x, y, "ko-")->marker_size(7);
    hold(on);
    plot(gridX, p1, "b--")->line_width(2);
    plot(gridX, p2, "r-")->line_width(2);
    legend({"Табличные данные", "P1(x)", "P2(x)"});
    xlabel("x");
    ylabel("y");
    grid(on);
    auto ax = gca();
    ax->run_command("set terminal qt size 950,650 font 'Helvetica,11'");
    ax->run_commands();
    ax->run_command("pause mouse close");
    fig->backend()->render_data();
}

int main() {
    try {
        cubicSpline();
        leastSquares();
    } catch (const exception& e) {
        cerr << e.what() << endl;
        return 1;
    }
}
