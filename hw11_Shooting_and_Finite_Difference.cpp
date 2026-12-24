/*
ДЗ №11. Краевая задача, вариант 12

Входные данные:
    x(x - 1)y'' - xy' + y = 0 на [1, 3].
    y'(1) = 3, y(3) - 3y'(3) = -4.

Результат:
    Значения решения в узлах, абсолютные ошибки и невязки на границах.
    Сравниваем ошибки на двух сетках.

Условия:
    В точке x = 1 уравнение даёт y(1) = y'(1).
    При стрельбе подбираем начальную вторую производную.

Пример исходных данных (заданы в программе):
    Основной шаг 0.1, шаг для проверки 0.05.
*/

#include <algorithm>
#include <cmath>
#include <iomanip>
#include <iostream>
#include <stdexcept>
#include <vector>

using namespace std;

double exact(double x) {
    return 2 + x + 2*x*log(x);
}

vector<double> sweep(const vector<double>& a, const vector<double>& b,
                     const vector<double>& c, const vector<double>& rhs) {
    int n = b.size() - 1;
    vector<double> alpha(n+1), beta(n+1), y(n+1);

    // После исключения y[2] коэффициент b[0] равен нулю.
    // Начинаем справа и выражаем y[i] через y[i-1].
    alpha[n] = -a[n] / b[n];
    beta[n] = rhs[n] / b[n];
    for (int i = n-1; i >= 0; --i) {
        double denominator = b[i] + c[i]*alpha[i+1];
        if (abs(denominator) < 1e-14)
            throw runtime_error("Нулевой знаменатель в прогонке");
        alpha[i] = -a[i] / denominator;
        beta[i] = (rhs[i] - c[i]*beta[i+1]) / denominator;
    }

    y[0] = beta[0];
    for (int i = 1; i <= n; ++i)
        y[i] = alpha[i]*y[i-1] + beta[i];
    return y;
}

vector<double> finiteDifference(int n, double h) {
    vector<double> a(n+1), b(n+1), c(n+1), rhs(n+1);

    // Центральные разности. Умножаем каждую строку на h^2.
    for (int i = 1; i < n; ++i) {
        double x = 1 + i*h;
        double p = x*(x-1);
        a[i] = p + x*h/2;
        b[i] = -2*p + h*h;
        c[i] = p - x*h/2;
    }

    // -3y0 + 4y1 - y2 = 6h. Убираем y2 с помощью первой внутренней строки.
    b[0] = 0;  // -3 + a[1]/c[1] = 0
    c[0] = 4 + b[1]/c[1];
    rhs[0] = 6*h;

    // -3y[n-2] + 12y[n-1] + (2h-9)y[n] = -8h. Убираем y[n-2].
    a[n] = 12 + 3*b[n-1]/a[n-1];
    b[n] = 2*h - 9 + 3*c[n-1]/a[n-1];
    rhs[n] = -8*h;

    return sweep(a, b, c, rhs);
}

// После дифференцирования уравнения получаем (x-1)(x*y'')' = 0.
// Поэтому x*y'' = eta. Система y' = z, z' = eta/x регулярна при x = 1.
double rungeKutta(double eta, double h, vector<double>& y, double& z) {
    y[0] = 3;
    z = 3;
    for (size_t i = 0; i+1 < y.size(); ++i) {
        double x = 1 + i*h;
        double k1 = h*z;
        double l1 = h*eta/x;
        double k2 = h*(z + l1/2);
        double l2 = h*eta/(x + h/2);
        double k3 = h*(z + l2/2);
        double l3 = h*eta/(x + h/2);
        double k4 = h*(z + l3);
        double l4 = h*eta/(x + h);

        y[i+1] = y[i] + (k1 + 2*k2 + 2*k3 + k4)/6;
        z += (l1 + 2*l2 + 2*l3 + l4)/6;
    }
    return y.back() - 3*z + 4;
}

vector<double> shooting(int n, double h, double& eta, double& z) {
    vector<double> y(n+1);
    double previous = 0;
    eta = 1;
    double phiPrev = rungeKutta(previous, h, y, z);
    double phi = rungeKutta(eta, h, y, z);

    // Метод секущих для невязки правого условия.
    for (int i = 0; i < 20 && abs(phi) > 1e-12; ++i) {
        if (abs(phi - phiPrev) < 1e-14)
            throw runtime_error("Не удалось построить секущую");
        double next = eta - phi*(eta - previous)/(phi - phiPrev);
        previous = eta;
        phiPrev = phi;
        eta = next;
        phi = rungeKutta(eta, h, y, z);
    }
    if (abs(phi) > 1e-12)
        throw runtime_error("Стрельба не сошлась");
    return y;
}

void solve(double h, double& maxFD, double& maxShot) {
    int n = round(2/h);
    double eta, z;
    vector<double> u = finiteDifference(n, h);
    vector<double> v = shooting(n, h, eta, z);

    cout << fixed << setprecision(2) << "\nh = " << h
         << setprecision(10) << ", y''(1) при стрельбе = " << eta
         << "\n    x          Точное             КРМ        Стрельба       Ошибка КРМ  Ошибка стрельбы\n";
    maxFD = maxShot = 0;
    for (int i = 0; i <= n; ++i) {
        double x = 1 + i*h;
        double value = exact(x);
        double e1 = abs(u[i] - value);
        double e2 = abs(v[i] - value);
        maxFD = max(maxFD, e1);
        maxShot = max(maxShot, e2);
        cout << fixed << setprecision(2) << setw(5) << x << setprecision(10)
             << setw(16) << value << setw(16) << u[i] << setw(16) << v[i]
             << scientific << setprecision(6) << setw(16) << e1 << setw(16) << e2 << '\n';
    }

    double left = (-3*u[0] + 4*u[1] - u[2])/(2*h) - 3;
    double right = u[n] - 3*(3*u[n] - 4*u[n-1] + u[n-2])/(2*h) + 4;
    double shotRight = v[n] - 3*z + 4;
    cout << "Максимальные ошибки (КРМ, стрельба): " << maxFD << ", " << maxShot
         << "\nНевязки КРМ слева и справа: " << abs(left) << ", " << abs(right)
         << "\nСтрельба: y'(1) = 3 задано, невязка справа = " << abs(shotRight) << '\n';
    if (max({abs(left), abs(right), abs(shotRight)}) > 1e-9)
        throw runtime_error("Нарушены граничные условия");
}

int main() {
    double fd1, fd2, shot1, shot2;
    solve(0.1, fd1, shot1);
    solve(0.05, fd2, shot2);
    cout << fixed << setprecision(4)
         << "\nПри уменьшении шага вдвое максимальная ошибка уменьшилась:"
         << "\nКРМ в " << fd1/fd2 << " раза, стрельба в " << shot1/shot2 << " раза.\n";
    return (fd2 < fd1 && shot2 < shot1) ? 0 : 1;
}
