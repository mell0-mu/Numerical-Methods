/*
ДЗ №10. Задача Коши, вариант 12

Входные данные:
    Уравнение y' = (y² + xy) / x², начальное значение y(1) = 1 и шаг h.

Результат:
    Сравниваем обычный и первый улучшенный методы Эйлера с методом
    Рунге — Кутты 4-го порядка. Выводим решения и абсолютные ошибки
    во всех узлах, находим максимальные ошибки и строим общий график.

Условия:
    Шаг постоянный. В первом улучшенном методе Эйлера берём наклон
    в середине шага. Ошибки считаем относительно y = x / (1 - ln(x)).

Пример исходных данных (заданы в программе):
    Отрезок [1, 2], h = 0.1, y(1) = 1.
*/

#include <algorithm>
#include <cmath>
#include <iomanip>
#include <iostream>
#include <vector>
#include <matplot/matplot.h>

using namespace std;

const double h = 0.1;
const int n = 10;

double f(double x, double y) {
    return (y*y + x*y) / (x*x);
}

double exact(double x) {
    return x / (1 - log(x));
}

// Каждый метод возвращает значение в следующем узле.
double euler(double x, double y) {
    return y + h * f(x, y);
}

double improvedEuler(double x, double y) {
    double xMid = x + h/2;
    double yMid = y + h/2 * f(x, y);
    return y + h * f(xMid, yMid);
}

double rungeKutta(double x, double y) {
    double k1 = h * f(x, y);
    double k2 = h * f(x + h/2, y + k1/2);
    double k3 = h * f(x + h/2, y + k2/2);
    double k4 = h * f(x + h, y + k3);
    return y + (k1 + 2*k2 + 2*k3 + k4) / 6;
}

void drawGraph(const vector<double>& x, const vector<double>& y1,
               const vector<double>& y2, const vector<double>& y4) {
    using namespace matplot;

    // Для гладкой точной кривой берём дополнительные точки только на графике.
    vector<double> points = linspace(x.front(), x.back(), 301);
    vector<double> values;
    for (double t : points)
        values.push_back(exact(t));

    auto fig = figure(true);
    plot(points, values, "k-")->line_width(2);
    hold(on);
    plot(x, y1, "ro--")->line_width(1.5);
    plot(x, y2, "bs--")->line_width(1.5);
    plot(x, y4, "g^:")->marker_size(7);
    legend({"Точное решение", "Эйлер", "Первый улучшенный Эйлер", "Рунге — Кутта 4"});
    xlabel("x");
    ylabel("y");
    grid(on);

    auto ax = gca();
    ax->run_command("set terminal qt size 1000,650 font 'Helvetica,11'");
    ax->run_commands();
    ax->run_command("pause mouse close");
    fig->backend()->render_data();
}

int main() {
    vector<double> x(n+1), y1(n+1), y2(n+1), y4(n+1);
    vector<double> error1(n+1), error2(n+1), error4(n+1);
    x[0] = 1;
    y1[0] = y2[0] = y4[0] = 1;

    for (int i = 0; i < n; ++i) {
        x[i+1] = x[0] + (i+1)*h;
        y1[i+1] = euler(x[i], y1[i]);
        y2[i+1] = improvedEuler(x[i], y2[i]);
        y4[i+1] = rungeKutta(x[i], y4[i]);
    }

    cout << "Значения решения\n"
         << "   x          Точное           Эйлер      Ул. Эйлер             РК4\n";
    for (int i = 0; i <= n; ++i) {
        double value = exact(x[i]);
        error1[i] = abs(value - y1[i]);
        error2[i] = abs(value - y2[i]);
        error4[i] = abs(value - y4[i]);

        cout << fixed << setprecision(1) << setw(4) << x[i] << setprecision(10)
             << setw(16) << value << setw(16) << y1[i]
             << setw(16) << y2[i] << setw(16) << y4[i] << '\n';
    }

    cout << "\nАбсолютные погрешности\n"
         << "   x           Эйлер      Ул. Эйлер             РК4\n";
    for (int i = 0; i <= n; ++i) {
        cout << fixed << setprecision(1) << setw(4) << x[i] << scientific << setprecision(8)
             << setw(16) << error1[i] << setw(16) << error2[i] << setw(16) << error4[i] << '\n';
    }
    cout << "Макс" << setw(16) << *max_element(error1.begin(), error1.end())
         << setw(16) << *max_element(error2.begin(), error2.end())
         << setw(16) << *max_element(error4.begin(), error4.end()) << endl;

    drawGraph(x, y1, y2, y4);
}
