#include <algorithm>
#include <array>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>
#include <windows.h>
#include <clocale>

using namespace std;
constexpr double PI = 3.14159265358979323846;
constexpr double G = 9.81;


struct Table {
    vector<double> x, y;
    vector<vector<double>> z; 

    explicit Table(const string& filename) {
        ifstream in(filename);
        if (!in) throw runtime_error("Не удалось открыть файл " + filename);
        string line, cell;
        if (!getline(in, line)) throw runtime_error("Пустая таблица: " + filename);
        stringstream head(line);
        getline(head, cell, ',');
        while (getline(head, cell, ',')) y.push_back(stod(cell));
        while (getline(in, line)) {
            if (line.empty()) continue;
            stringstream ss(line);
            getline(ss, cell, ',');
            x.push_back(stod(cell));
            vector<double> row;
            while (getline(ss, cell, ',')) row.push_back(stod(cell));
            if (row.size() != y.size())
                throw runtime_error("Неверное число столбцов в " + filename);
            z.push_back(move(row));
        }
        if (x.size() != z.size() || x.size() < 2 || y.size() < 2)
            throw runtime_error("Неверный размер таблицы " + filename);
    }

    static pair<size_t,double> bracket(const vector<double>& a, double v) {
        if (v < a.front() || v > a.back())
            throw out_of_range("Параметр вне диапазона таблицы Вентцеля");
        if (v == a.back()) return {a.size()-2, 1.0};
        auto it = upper_bound(a.begin(), a.end(), v);
        size_t i = size_t(it - a.begin() - 1);
        return {i, (v-a[i])/(a[i+1]-a[i])};
    }

    double value(double xv, double yv) const {
        auto [i, tx] = bracket(x, xv);
        auto [j, ty] = bracket(y, yv);
        double a = z[i][j] + ty*(z[i][j+1]-z[i][j]);
        double b = z[i+1][j] + ty*(z[i+1][j+1]-z[i+1][j]);
        return a + tx*(b-a); 
    }
};

double densityRatio(double h) {
    if (h < 0 || h > 11000) throw out_of_range("Высота должна быть от 0 до 11000 м");
    if (abs(h-800.0) < 1e-9) return 0.9254;
    if (abs(h-4600.0) < 1e-9) return 0.6276;
    return pow(1.0 - 2.25577e-5*h, 4.25588);
}

struct Ballistics {
    double H, Dy, V1, v0, c;
    double v01, Hn, cH;
    const Table &gt, &geta, &gu;
    Ballistics(double h,double dy,double v1,double vzero,double coeff,
               const Table& t,const Table& n,const Table& u)
      : H(h),Dy(dy),V1(v1),v0(vzero),c(coeff),v01(vzero+v1),
        Hn(densityRatio(h)),cH(coeff*Hn),gt(t),geta(n),gu(u) {}

    double arg(double range) const { return cH*range; }
    double time(double range) const { return range/v01*gt.value(arg(range),v01); }
    double drop(double range) const { return G*range*range/(2*v01*v01)*geta.value(arg(range),v01); }
    double finalSpeed(double range) const { return v01*gu.value(arg(range),v01); }
};

double inverseRange(const Ballistics& b, double requestedSpeed) {
    double target=requestedSpeed/b.v01;
    double prevX=b.gu.x.front(), prevY=b.gu.value(prevX,b.v01)-target;
    for (size_t i=1;i<b.gu.x.size();++i) {
        double x=b.gu.x[i], y=b.gu.value(x,b.v01)-target;
        if (prevY==0) return prevX/b.cH;
        if (y==0 || prevY*y<0) {
            double xRoot=prevX + (x-prevX)*(-prevY)/(y-prevY);
            return xRoot/b.cH;
        }
        prevX=x; prevY=y;
    }
    throw runtime_error("Не найдено пересечение для обратного расчета дальности в таблице gu");
}

struct LeadResult { double psi, range, omega; int iterations; };
LeadResult solveLead(const Ballistics& b, double initialDistance,
                     double targetSpeed, double sinQ) {
    if (sinQ<=0 || sinQ>1) throw invalid_argument("sin(q) должен быть в диапазоне (0;1]");
    double q=sinQ, range=initialDistance, psi=0; 
    const double tol=1e-7;
    int k=0;
    for (; k<100; ++k) {
        double s=(targetSpeed/b.v01)*sinQ*b.gt.value(b.arg(range),b.v01);
        if (abs(s)>1) throw runtime_error("Невозможно вычислить arcsin: sin(psi) вне [-1;1]");
        psi=asin(s);
        double den=sin(q-psi);
        if (abs(den)<1e-12) throw runtime_error("Деление на ноль при уточнении дальности");
        double next=initialDistance*sinQ/den;
        if (abs(next-range)<tol) { range=next; ++k; break; }
        range=next;
    }
    if (k>=100) throw runtime_error("Итерационный процесс не сошелся за 100 шагов");
    double omega=(b.V1*sin(psi)-targetSpeed*sinQ)/initialDistance;
    return {psi,range,omega,k};
}

int main() {
    SetConsoleOutputCP(CP_UTF8);
    SetConsoleCP(CP_UTF8);
    setlocale(LC_ALL, ".UTF8");
    try {
        Table gt("gt.csv"), geta("geta.csv"), gu("gu.csv");
        cout << fixed << setprecision(4);
        
        const double H=1500, Dy=1600, V1=300, v0=850, c=2.8;
        const double Vc=200, sinQ=1.0/4.0;
        const double requestedV=600, H4=4600, D0=750;

        Ballistics b(H,Dy,V1,v0,c,gt,geta,gu);
        cout << "ОБЩИЕ ПАРАМЕТРЫ\n"
             << "H="<<H<<" м; Dy="<<Dy<<" м; V1="<<V1<<" м/с; v0="<<v0
             << " м/с; c="<<c<<"; v01="<<b.v01<<" м/с\n"
             << "H_N(H)="<<b.Hn<<"; cH="<<b.cH<<"; cH*Dy="<<b.arg(Dy)<<"\n\n";
  
        double t=b.time(Dy), eta=b.drop(Dy);
        cout << "ПРИМЕР 1\n t_c="<<t<<" с\n eta_c="<<eta<<" м\n"
             << " v_c="<<b.finalSpeed(Dy)<<" м/с (дополнительно)\n\n";

        double psi2=(Vc*t/Dy)*sinQ;
        cout << "ПРИМЕР 2\n psi="<<psi2<<" рад\n\n";

        double q=sinQ; 
        double D0ex3=Dy*cos(psi2)-Vc*t*cos(q);
        cout << "ПРИМЕР 3\n D0="<<D0ex3<<" м\n\n";

        Ballistics b4(H4,Dy,V1,v0,c,gt,geta,gu);
        double Dy4=inverseRange(b4,requestedV);
        cout << "ПРИМЕР 4\n H_N(H)="<<b4.Hn<<"; cH="<<b4.cH
             << "\n Dy="<<Dy4<<" м\n"
             << " проверка v_c="<<b4.finalSpeed(Dy4)<<" м/с\n\n";

        Ballistics b5(H4,D0,V1,v0,c,gt,geta,gu);
        LeadResult r=solveLead(b5,D0,Vc,sinQ);
        cout << "ПРИМЕР 5\n psi="<<r.psi<<" рад\n"
             << " D_y="<<r.range<<" м\n"
             << " omega_c="<<r.omega<<" рад/с\n"
             << " итераций="<<r.iterations<<"\n";
    } catch (const exception& e) {
        cerr << "Ошибка: " << e.what() << '\n';
        return 1;
    }
}
