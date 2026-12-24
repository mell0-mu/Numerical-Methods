/*
ДЗ №9. Численное дифференцирование и интегрирование, вариант 12

Входные данные:
    3.4. Таблица значений y и точка X*.
    3.5. Функция f(x) = x / (x^3 + 8), границы интеграла и два шага.

Результат:
    Первая и вторая производные в X*. Значения интеграла тремя методами,
    уточнение по Рунге — Ромбергу, оценки и фактические ошибки.

Условия:
    Слева и справа от X* шаги разные. Используем разделённые разности.
    Для метода Симпсона число отрезков должно быть чётным.

Пример исходных данных (заданы в программе):
    x = {-1, -0.4, 0.2, 0.6, 1}
    y = {-1.4142, -0.55838, 0.27870, 0.84008, 1.4142}
    X* = 0.2
    Отрезок [-1, 1], шаги 0.5 и 0.25
*/

#include <cmath>
#include <iomanip>
#include <iostream>
#include <stdexcept>

using namespace std;

void differentiate() {
    const double x[] = {-1, -0.4, 0.2, 0.6, 1};
    const double y[] = {-1.4142, -0.55838, 0.27870, 0.84008, 1.4142};
    const double X = x[2];

    cout << "3.4. Численное дифференцирование\n"
         << " i         x           y\n" << fixed << setprecision(5);
    for (int i = 0; i < 5; ++i)
        cout << setw(2) << i << setw(10) << x[i] << setw(12) << y[i] << '\n';

    // Берём узел X* и два его ближайших соседа.
    double hLeft = X - x[1];
    double hRight = x[3] - X;
    double left = (y[2] - y[1]) / hLeft;
    double right = (y[3] - y[2]) / hRight;
    double difference = (right - left) / (x[3] - x[1]);

    // Дифференцируем квадратичный многочлен Ньютона.
    double first = left + difference * (2*X - x[1] - x[2]);
    double second = 2 * difference;
    cout << "X* = " << X << ", шаг слева = " << hLeft << ", справа = " << hRight
         << setprecision(10) << "\nРазности первого порядка: " << left << ", " << right
         << "\nРазность второго порядка: " << difference
         << "\ny'(X*)  = " << first << "\ny''(X*) = " << second << '\n';
}

const double A = -1, B = 1;
const double H1 = 0.5, H2 = 0.25;

double f(double x) {
    return x / (x*x*x + 8);
}

double rectangles(double h) {
    int n = round((B - A) / h);
    double sum = 0;
    for (int i = 0; i < n; ++i)
        sum += f(A + (i + 0.5)*h);
    return h * sum;
}

double trapezoids(double h) {
    int n = round((B - A) / h);
    double sum = (f(A) + f(B)) / 2;
    for (int i = 1; i < n; ++i)
        sum += f(A + i*h);
    return h * sum;
}

double simpson(double h) {
    int n = round((B - A) / h);
    if (n % 2 != 0)
        throw runtime_error("Для формулы Симпсона нужно чётное число отрезков");

    double sum = f(A) + f(B);
    for (int i = 1; i < n; ++i) {
        int weight = (i % 2 == 0) ? 2 : 4;
        sum += weight * f(A + i*h);
    }
    return h * sum / 3;
}

double rungeRomberg(double coarse, double fine, int p) {
    return fine + (fine - coarse) / (pow(H1 / H2, p) - 1);
}

// Первообразная после разложения знаменателя на (x + 2)(x^2 - 2x + 4).
double primitive(double x) {
    return -log(x + 2)/6 + log(x*x - 2*x + 4)/12
           + atan((x - 1)/sqrt(3.0)) / (2*sqrt(3.0));
}

void compare(const char* name, double method(double), int p, double factor, double exact) {
    double coarse = method(H1);
    double fine = method(H2);
    double refined = rungeRomberg(coarse, fine, p);

    cout << "\n" << name << " (p = " << p << ")\n";
    for (double h : {H1, H2}) {
        double value = (h == H1) ? coarse : fine;
        double error = abs(value - exact);
        double bound = (B - A) * factor * pow(h, p);
        cout << fixed << setprecision(2) << setw(6) << h
             << setprecision(12) << setw(19) << value
             << scientific << setprecision(6) << setw(17) << error << setw(17) << bound << '\n';
        if (error > bound)
            throw runtime_error("Ошибка превысила теоретическую оценку");
    }
    cout << "   РР" << fixed << setprecision(12) << setw(19) << refined
         << scientific << setprecision(6) << setw(17) << abs(refined - exact)
         << setw(17) << "-" << '\n';
}

void integrate() {
    double exact = primitive(B) - primitive(A);
    // В ряде f(x) = x/8 - x^4/64 + ... при x = -1 все ненулевые
    // слагаемые чётных производных одного знака и максимальны по модулю.
    const double M2 = 102.0 / 343;     // |f''(-1)|
    const double M4 = 67128.0 / 16807; // |f^(4)(-1)|

    cout << "\n3.5. Интеграл x/(x^3 + 8) на [-1, 1]\n"
         << fixed << setprecision(15) << "Эталон = " << exact
         << "\nРР — уточнение по Рунге — Ромбергу"
         << "\n     h           Интеграл           Ошибка          Граница\n";
    compare("Центральные прямоугольники", rectangles, 2, M2/24, exact);
    compare("Трапеции", trapezoids, 2, M2/12, exact);
    compare("Симпсон", simpson, 4, M4/180, exact);
}

int main() {
    differentiate();
    integrate();
}
