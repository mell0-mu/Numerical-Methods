/*
ДЗ №6. Метод Ньютона для системы уравнений, вариант 12

Входные данные:
    x1 - cos(x2) = a
    x2 - sin(x1) = a
    Начальную точку выбираем по пересечению графиков.

Результат:
    Координаты точки пересечения, число шагов и невязка каждого уравнения.
    Обе кривые и найденную точку показываем на одном графике.

Условия:
    Ищем положительные x1 и x2. Углы заданы в радианах.
    На каждом шаге определитель матрицы Якоби должен отличаться от нуля.
    Завершаем расчёт, когда обе поправки по модулю меньше EPS.

Пример исходных данных (заданы в программе):
    a = 3
    x1 = 2.2, x2 = 3.8
    EPS = 0.000001
*/

#include <algorithm>
#include <cmath>
#include <iomanip>
#include <iostream>
#include <stdexcept>
#include <vector>
#include <matplot/matplot.h>

using namespace std;

const double A = 3.0;
const double EPS = 1e-6;

double f1(double x1, double x2) {
    return x1 - cos(x2) - A;
}

double f2(double x1, double x2) {
    return x2 - sin(x1) - A;
}

int newton(double& x1, double& x2) {
    for (int k = 1; k <= 100; ++k) {
        double F1 = f1(x1, x2);
        double F2 = f2(x1, x2);

        // Матрица Якоби в текущей точке.
        double j11 = 1, j12 = sin(x2);
        double j21 = -cos(x1), j22 = 1;
        double detJ = j11 * j22 - j12 * j21;
        if (abs(detJ) < 1e-12)
            throw runtime_error("Определитель матрицы Якоби близок к нулю");

        // Решаем J * dx = -F по правилу Крамера.
        double det1 = F1 * j22 - j12 * F2;
        double det2 = j11 * F2 - F1 * j21;
        double dx1 = -det1 / detJ;
        double dx2 = -det2 / detJ;

        // Обе поправки считаем в одной точке и только потом меняем координаты.
        x1 += dx1;
        x2 += dx2;

        if (max(abs(dx1), abs(dx2)) < EPS)
            return k;
    }
    throw runtime_error("Метод Ньютона не сошёлся за 100 итераций");
}

void drawGraph(double x1, double x2) {
    using namespace matplot;
    vector<double> t, first, second;
    // Обе координаты решения лежат в [2, 4].
    for (int i = 0; i <= 500; ++i) {
        double u = 1.75 + 0.005 * i;
        t.push_back(u);
        first.push_back(A + cos(u));
        second.push_back(A + sin(u));
    }

    auto fig = figure(true);
    plot(first, t)->line_width(2);
    hold(on);
    plot(t, second)->line_width(2);
    plot(vector<double>{x1}, vector<double>{x2}, "ko")->marker_size(9);
    legend({"x1 = 3 + cos(x2)", "x2 = 3 + sin(x1)", "Solution"});
    xlabel("x1");
    ylabel("x2");
    xlim({1.75, 4.25});
    ylim({1.75, 4.25});
    grid(on);

    // Интерактивное окно gnuplot с двумя кривыми.
    auto ax = gca();
    ax->run_command("set terminal qt size 800,800 font 'Helvetica,11'");
    ax->run_commands();
    ax->run_command("pause mouse close");
    fig->backend()->render_data();
}

int main() {
    try {
        // Начальное приближение по пересечению кривых.
        double x1 = 2.2, x2 = 3.8;
        cout << "Начальная точка (" << x1 << ", " << x2 << ")\n";
        int iterations = newton(x1, x2);
        double r1 = abs(f1(x1, x2));
        double r2 = abs(f2(x1, x2));

        cout << fixed << setprecision(12)
             << "x1 = " << x1 << "\nx2 = " << x2
             << "\nИтераций = " << iterations << scientific << setprecision(4)
             << "\n|F1| = " << r1 << "\n|F2| = " << r2 << endl;

        bool positive = x1 > 0 && x2 > 0;
        bool accurate = r1 < EPS && r2 < EPS;
        if (!positive || !accurate)
            throw runtime_error("Решение не прошло проверку");
        cout << "Обе координаты положительны, невязки меньше 10^-6." << endl;
        drawGraph(x1, x2);
    } catch (const exception& e) {
        cerr << e.what() << endl;
        return 1;
    }
}
