/*
ДЗ №5. Поиск положительных корней, вариант 12

Входные данные:
    Уравнение 3^x - 5x^2 + 1 = 0 и два отрезка, выбранные по графику.
    Вычисления начинаем с правого конца каждого отрезка.

Результат:
    Для каждого корня выводим ответы обоих методов, число шагов и |f(x)|.
    На графике корни видны в точках пересечения кривой с осью x.

Условия:
    На каждом отрезке должен быть один корень.
    Останавливаемся, когда соседние приближения отличаются меньше чем на EPS.

Пример исходных данных (заданы в программе):
    Отрезки [0.8, 0.9] и [3.9, 4.0]
    EPS = 0.000001
*/

#include <iostream>
#include <iomanip>
#include <cmath>
#include <vector>
#include <stdexcept>
#include <matplot/matplot.h>

using namespace std;

const double EPS = 1e-6;
const int MAX_ITER = 1000;

// Исходная функция
double f(double x) {
    return pow(3.0, x) - 5 * x * x + 1;
}

// Производная
double df(double x) {
    return pow(3.0, x) * log(3.0) - 10 * x;
}

double ddf(double x) {
    return pow(3.0, x) * log(3.0) * log(3.0) - 10;
}

// Итерационная функция для первого корня
double phi1(double x) {
    return sqrt((pow(3.0, x) + 1) / 5);
}

// Итерационная функция для второго корня
double phi2(double x) {
    return log(5 * x * x - 1) / log(3.0);
}

// Для каждого корня передаём свою функцию phi.
double simpleIteration(double phi(double), double x, int& steps) {
    for (int i = 1; i <= MAX_ITER; i++) {
        double next = phi(x);

        if (!isfinite(next))
            throw runtime_error("Некорректное значение на итерации");

        if (abs(next - x) < EPS) {
            steps = i;
            return next;
        }

        x = next;
    }

    throw runtime_error("Превышено число итераций");
}

// Метод Ньютона
double newton(double x, int& steps) {
    for (int i = 1; i <= MAX_ITER; i++) {
        double derivative = df(x);
        if (abs(derivative) < 1e-12)
            throw runtime_error("Производная близка к нулю");

        double next = x - f(x) / derivative;

        if (!isfinite(next))
            throw runtime_error("Некорректное значение на итерации");

        if (abs(next - x) < EPS) {
            steps = i;
            return next;
        }

        x = next;
    }

    throw runtime_error("Превышено число итераций");
}

// Построение графика
void drawGraph() {
    using namespace matplot;

    vector<double> x, y, zero;

    for (double t = 0; t <= 4.2; t += 0.01) {
        x.push_back(t);
        y.push_back(f(t));
        zero.push_back(0);
    }

    auto fig = figure(true);
    plot(x, y)->line_width(2);

    hold(on);
    plot(x, zero, "k--");

    title("f(x) = 3^x - 5x^2 + 1");
    xlabel("x");
    ylabel("f(x)");
    grid(on);
    xlim({0, 4.2});

    // Ждём, пока пользователь закроет график.
    auto ax = gca();
    ax->run_command("set terminal qt size 1000,600 font \"Helvetica,10\"");
    ax->run_commands();
    ax->run_command("pause mouse close");
    fig->backend()->render_data();
}

void printResult(double x, int steps) {
    cout << "Итераций = " << steps << ", ";
    cout << fixed << setprecision(10) << "x = " << x
         << scientific << setprecision(3) << ", |f(x)| = " << abs(f(x)) << endl;
}

void solve(double phi(double), double a, double b, double q) {
    // f'' возрастает, поэтому при постоянном знаке f'' функция f' монотонна.
    double x0 = b;
    if (f(a) * f(b) >= 0 || ddf(a) * ddf(b) <= 0 ||
        df(a) * df(b) <= 0 || f(x0) * ddf(x0) <= 0)
        throw runtime_error("Не выполнены условия метода Ньютона");

    // Обе функции φ возрастают на своих отрезках.
    if (phi(a) < a || phi(b) > b || q >= 1)
        throw runtime_error("Не выполнены условия простой итерации");
    cout << fixed << setprecision(6) << "\nУсловия сходимости выполнены, q = " << q;
    cout << fixed << setprecision(1) << "\nНачальное приближение x0 = " << x0 << endl;
    int steps = 0;
    double root1 = simpleIteration(phi, x0, steps);
    cout << "Простая итерация. ";
    printResult(root1, steps);

    double root2 = newton(x0, steps);
    cout << "Метод Ньютона.    ";
    printResult(root2, steps);

    if (abs(root1 - root2) > EPS)
        throw runtime_error("Результаты методов расходятся");
}

int main() {
    try {
        // По графику выбираем правые концы интервалов [0.8, 0.9] и [3.9, 4.0].
        // Максимум φ₁′ достигается справа, а φ₂′ — слева.
        double q1 = pow(3.0, 0.9) * log(3.0) / (10 * phi1(0.9));
        double q2 = 10 * 3.9 / ((5 * 3.9 * 3.9 - 1) * log(3.0));
        solve(phi1, 0.8, 0.9, q1);
        solve(phi2, 3.9, 4.0, q2);
        drawGraph();
    } catch (const exception& e) {
        cerr << e.what() << endl;
        return 1;
    }
}
