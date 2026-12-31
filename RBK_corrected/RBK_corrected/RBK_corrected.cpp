#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif
#include <cmath>
#include <cstdio>
#ifdef _WIN32
#include <windows.h>
#endif

struct Atm { double TN, sqTN, sqP; };
Atm sa81(double y) {
    const double T0 = 288.15, L = 0.0065, p0 = 101325.0;
    double TN = (T0 - L * y) / T0;
    return { TN, std::sqrt(TN), std::sqrt(p0 / (p0 * std::pow(TN,5.2558797))) };
}

double bil(double b, double dv0, double dH, double c, double w0, double wH) {
    return b + dv0 * w0 + dH * wH + c * w0 * wH;
}

double to40(double v25, double v50) { return v25 + (v50 - v25) * (40.0 - 25.0) / 25.0; }

int main() {
#ifdef _WIN32
    SetConsoleOutputCP(CP_UTF8);
#endif
    const double D2R = M_PI / 180.0;
    const double lam0 = 0, v0 = 900, vth1 = 200, H = 1700;
    const double vth2 = 40, dv = 30, yc = 1150;

    Atm a = sa81(yc);
    double Hs = (H - yc) / a.TN, v0s = v0 / a.sqTN, vths = vth1 * a.sqP;
    printf("SA-81: TN=%.5f sqTN=%.5f sqP=%.5f\n", a.TN, a.sqTN, a.sqP);
    printf("Fict: H*=%.1f m  v0*=%.1f km/h  vt1*=%.2f m/s\n", Hs, v0s, vths);

    double w0t = (v0s - 900) / 100.0, wHt = (Hs - 500) / 100.0;
    double T200 = bil(10.99, 0.09, 1.12, 0.01, w0t, wHt);
    double T300 = bil(10.57, 0.07, 1.04, 0.01, w0t, wHt);
    double Tst = T200 + (T300 - T200) * (vths - 200) / 100.0;
    printf("T*=%.3f -> t1=%.2f s\n", Tst, Tst * a.sqTN);

    double w0v = (v0s - 800) / 200.0, wHv = (Hs - 400) / 400.0, wV = (vths - 200) / 200.0;
    double V200 = bil(163, 14, -2, -6, w0v, wHv);
    double V400 = bil(213, 33, 7, -7, w0v, wHv);
    double L200 = bil(28.5, -2.9, 12.1, -0.2, w0v, wHv);
    double L400 = bil(23.5, -3.6, 7.2, -1.5, w0v, wHv);
    double Vst = V200 + (V400 - V200) * wV, Lst = L200 + (L400 - L200) * wV;
    double v1 = Vst * a.sqTN, lam1 = -Lst;
    printf("V*=%.2f -> v1=%.1f m/s;  lam1=%.2f grad\n", Vst, v1, lam1);

    double dlam = atan(dv / v1) / D2R, v11 = sqrt(v1 * v1 + dv * dv), v11k = v11 * 3.6;
    double l11 = lam1 + dlam, l12 = lam1 - dlam, l13 = lam1;
    const double LAM[] = { 0,-10,-20,-30,-40,-50,-60,-70,-80 };
    auto rnd = [&](double x) { double b = LAM[0];
    for (double Lq : LAM) if (fabs(Lq - x) < fabs(b - x)) b = Lq; return b; };
    double lam11 = rnd(l11), lam12 = rnd(l12), lam13 = rnd(l13);
    double dpsi = atan(dv / (v1 * cos(lam1 * D2R))) / D2R;
    printf("dlam=%.2f dpsi=%.2f v11=%.1f m/s (%.0f km/h)\n", dlam, dpsi, v11, v11k);
    printf("lam11=%g lam12=%g lam13=%g\n", lam11, lam12, lam13);

    double w0 = (v11k - 600) / 200.0, wH = (yc - 1000) / 200.0;

    double x21 = to40(bil(180, 18, 3, 0, w0, wH), 
        bil(531, 67, 12, 2, w0, wH)); 

    double x23 = to40(bil(163, 16, 2, 1, w0, wH),
        bil(476, 60, 12, 2, w0, wH));

    double e25_1 = 2 * 163 - 180;   // (600,1000): 163 - (180-163) = 146
    double e25_2 = 2 * 179 - 198;   // (800,1000)
    double e25_3 = 2 * 165 - 183;   // (600,1200)
    double e25_4 = 2 * 182 - 201;   // (800,1200)
    double x22 = to40(bil(e25_1, e25_2 - e25_1, e25_3 - e25_1, e25_4 - e25_2 - e25_3 + e25_1, w0, wH),
        bil(411, 52, 11, 2, w0, wH));
    printf("x21=%.1f x22=%.1f x23=%.1f m\n", x21, x22, x23);

    double ap = (x21 - x22) / 2.0, bp = x23 * sin(dpsi * D2R);
    printf("a=%.1f m  b=%.1f m  S=%.1f m2\n", ap, bp, M_PI * ap * bp);
    return 0;
}

