#include <cmath>
#include <complex>
#include <iomanip>
#include <iostream>
#include <vector>

using namespace std;

const double EPSILON = 1e-9;
const double PI = acos(-1.0);

struct Nghiem {
    vector<double> Nguyen;
    vector<complex<double>> Phuc;
};


vector<double> giaihe(double m[3][3], double b[3]) {
    auto det = [](double a[3][3]) {
        return a[0][0] * (a[1][1] * a[2][2] - a[1][2] * a[2][1]) -
               a[0][1] * (a[1][0] * a[2][2] - a[1][2] * a[2][0]) +
               a[0][2] * (a[1][0] * a[2][1] - a[1][1] * a[2][0]);
    };

    double D[3][3];
    for (int i = 0; i < 3; i++)
        for (int j = 0; j < 3; j++)
            D[i][j] = m[i][j];
    double detD = det(D);

    if (abs(detD) < EPSILON) {
        cerr << "He phuong trinh vo nghiem hoac vo so nghiem!" << endl;
        return {};
    }

    double Dx[3][3], Dy[3][3], Dz[3][3];
    for (int i = 0; i < 3; i++) {
        for (int j = 0; j < 3; j++) {
            Dx[i][j] = (j == 0) ? b[i] : m[i][j];
            Dy[i][j] = (j == 1) ? b[i] : m[i][j];
            Dz[i][j] = (j == 2) ? b[i] : m[i][j];
        }
    }

    return {det(Dx) / detD, det(Dy) / detD, det(Dz) / detD};
}


Nghiem solveCubic(double a, double b, double c) {
    Nghiem sol;
    double p = b - (a * a) / 3.0;
    double q = (2 * a * a * a) / 27.0 - (a * b) / 3.0 + c;
    double delta = (q * q) / 4.0 + (p * p * p) / 27.0;

    if (delta > EPSILON) {  // 
        double u = cbrt(-q / 2.0 + sqrt(delta));
        double v = cbrt(-q / 2.0 - sqrt(delta));
        double x1 = u + v - a / 3.0;
        sol.Nguyen.push_back(x1);
        double Re = -(u + v) / 2.0 - a / 3.0;
        double Im = (u - v) * sqrt(3) / 2.0;
        sol.Phuc.push_back({Re, Im});
        sol.Phuc.push_back({Re, -Im});
    } else if (delta < -EPSILON) {  // 
        double r = sqrt(-p * p * p / 27.0);
        double phi = acos(-q / (2.0 * r));
        double k = 2 * sqrt(-p / 3.0);
        sol.Nguyen.push_back(k * cos(phi / 3.0) - a / 3.0);
        sol.Nguyen.push_back(k * cos((phi + 2 * PI) / 3.0) - a / 3.0);
        sol.Nguyen.push_back(k * cos((phi + 4 * PI) / 3.0) - a / 3.0);
    } else {  // 
        if (abs(q) < EPSILON) {
            sol.Nguyen.push_back(-a / 3.0);
            sol.Nguyen.push_back(-a / 3.0);
            sol.Nguyen.push_back(-a / 3.0);
        } else {
            double u = cbrt(-q / 2.0);
            sol.Nguyen.push_back(2 * u - a / 3.0);
            sol.Nguyen.push_back(-u - a / 3.0);
            sol.Nguyen.push_back(-u - a / 3.0);
        }
    }
    return sol;
}


void GiaiBac1() {
    cout << "\n=== GIAI TRUY HOI BAC 1 ===\n";
    double c, c1;
    double a0;

    cout << "Phuong trinh: c * a[n] = c1 * a[n-1]\n";
    cout << "Nhap c: "; cin >> c;
    if (c == 0) {
        cout << "Loi: He so c phai khac 0!\n";
        return;
    }
    cout << "Nhap c1: "; cin >> c1;
    cout << "Nhap a0: "; cin >> a0;

    int n;
    cout << "Nhap so luong phan tu muon liet ke: "; cin >> n;

    double A = c1 / c;
    vector<double> v(n + 1);
    v[0] = a0;

    for (int i = 1; i <= n; i++) {
        v[i] = A * v[i - 1];
    }

    cout << "Day so: ";
    for (auto it : v) cout << it << " ";
    cout << endl;

    cout << "Cong thuc tong quat: a[n] = " << a0 << " * (" << A << ")^n\n";

    int k;
    cout << "Nhap k de tinh a[k]: "; cin >> k;
   
    double ak = a0 * pow(A, k - 1);
    cout << "a[" << k << "] (theo logic cu k-1) = " << ak << "\n";
}

void GiaiBac2() {
    cout << "\n=== GIAI TRUY HOI BAC 2 ===\n";
    double c, c1, c2;
    double a0, a1;
    cout << "Phuong trinh: c * a[n] = c1 * a[n-1] + c2 * a[n-2]\n";

    cout << "Nhap c: "; cin >> c;
    if (c == 0) {
        cout << "Loi: c phai khac 0!\n";
        return;
    }
    cout << "Nhap c1: "; cin >> c1;
    cout << "Nhap c2: "; cin >> c2;
    cout << "Nhap a0: "; cin >> a0;
    cout << "Nhap a1: "; cin >> a1;

    c1 /= c;
    c2 /= c;

    int n;
    cout << "Nhap so luong phan tu muon liet ke: "; cin >> n;

    vector<double> v(n + 1);
    v[0] = a0;
    v[1] = a1;

    for (int i = 2; i <= n; i++) {
        v[i] = c1 * v[i - 1] + c2 * v[i - 2];
    }

    cout << "Day so: ";
    for (auto it : v) cout << it << " ";
    cout << endl;

    cout << "\n--- Phan tich cong thuc tong quat ---\n";
    cout << "PT Dac Trung: r^2 " << (c1 >= 0 ? "- " : "+ ") << abs(c1) << "r " 
         << (c2 >= 0 ? "- " : "+ ") << abs(c2) << " = 0\n";

    double delta = c1 * c1 + 4 * c2;
    cout << fixed << setprecision(4);

    int k;
    if (delta > 0) {
        double r1 = (c1 + sqrt(delta)) / 2;
        double r2 = (c1 - sqrt(delta)) / 2;
        cout << "2 nghiem thuc phan biet: r1=" << r1 << ", r2=" << r2 << endl;

        double A2 = (a1 - a0 * r1) / (r2 - r1);
        double A1 = a0 - A2;

        cout << "a[n] = " << A1 << "*(" << r1 << ")^n + " << A2 << "*(" << r2 << ")^n\n";
        
        cout << "Nhap k de tinh a[k]: "; cin >> k;
        double ak = A1 * pow(r1, k - 1) + A2 * pow(r2, k - 1);
        cout << "a[" << k << "] = " << ak << "\n";
    } else if (delta == 0) {
        double r = c1 / 2;
        cout << "Nghiem kep: r=" << r << endl;

        double A1 = a0;
        double A2 = (a1 - a0 * r) / r;

        cout << "a[n] = (" << A1 << " + " << A2 << "*n) * (" << r << ")^n\n";
        
        cout << "Nhap k de tinh a[k]: "; cin >> k;
        double ak = (A1 + A2 * (k - 1)) * pow(r, k - 1);
        cout << "a[" << k << "] = " << ak << "\n";
    } else {
        cout << "Nghiem phuc.\n";
        double real = c1 / 2.0;
        double imag = sqrt(-delta) / 2.0;
        double R = sqrt(real * real + imag * imag);
        double theta = atan2(imag, real);

        cout << "R = " << R << ", theta = " << theta << " rad\n";
        double alpha1 = a0;
        double alpha2 = (a1 / R - alpha1 * cos(theta)) / sin(theta);

        cout << "a[n] = " << R << "^n * (" << alpha1 << "*cos(n*theta) + " << alpha2 << "*sin(n*theta))\n";
        
        cout << "Nhap k de tinh a[k]: "; cin >> k;
        double ak = pow(R, (k - 1)) * (alpha1 * cos((k - 1) * theta) + alpha2 * sin((k - 1) * theta));
        cout << "a[" << k << "] = " << ak << "\n";
    }
}

void GiaiBac3() {
    cout << "\n=== GIAI TRUY HOI BAC 3 ===\n";
    cout << "a[n] = c1*a[n-1] + c2*a[n-2] + c3*a[n-3]\n";
    double c1, c2, c3;
    cout << "Nhap he so c1, c2, c3: ";
    cin >> c1 >> c2 >> c3;

    double a0, a1, a2;
    cout << "Nhap gia tri ban dau a0, a1, a2: ";
    cin >> a0 >> a1 >> a2;

  
    cout << "Cac so hang dau tien: ";
    double l0 = a0, l1 = a1, l2 = a2;
    cout << l0 << " " << l1 << " " << l2 << " ";
    for (int i = 0; i < 7; i++) {
        double temp = c1 * l2 + c2 * l1 + c3 * l0;
        l0 = l1;
        l1 = l2;
        l2 = temp;
        cout << temp << " ";
    }
    cout << "..." << endl;

    
    double A = -c1;
    double B = -c2;
    double C_coef = -c3;

    Nghiem roots = solveCubic(A, B, C_coef);

    cout << fixed << setprecision(4);
    cout << "\n--- Ket qua phan tich ---" << endl;

    long long k_inp;
    double ak_result = 0;
    bool solved = false;

   
    if (!roots.Phuc.empty()) {
        double r1 = roots.Nguyen[0];
        complex<double> r2 = roots.Phuc[0];

        double alpha = r2.real();
        double beta = abs(r2.imag());
        double rho = sqrt(alpha * alpha + beta * beta);
        double theta = atan2(beta, alpha);

        cout << "Nghiem PT dac trung:\n";
        cout << "r1 = " << r1 << "\n";
        cout << "r2,3 = " << alpha << " +/- " << beta << "i (rho=" << rho << ", theta=" << theta << " rad)\n";

        double M[3][3] = {
            {1, 1, 0},
            {r1, rho * cos(theta), rho * sin(theta)},
            {r1 * r1, rho * rho * cos(2 * theta), rho * rho * sin(2 * theta)}};
        double V[3] = {a0, a1, a2};

        vector<double> consts = giaihe(M, V);
        if (!consts.empty()) {
            cout << "\nCong thuc tong quat a[n]:" << endl;
            cout << "a[n] = " << consts[0] << " * (" << r1 << ")^n + "
                 << "(" << rho << ")^n * (" << consts[1] << " * cos(" << theta << "n) + "
                 << consts[2] << " * sin(" << theta << "n))" << endl;

            cout << "\nNhap so hang thu k can tinh: ";
            cin >> k_inp;
            ak_result = consts[0] * pow(r1, k_inp) +
                        pow(rho, k_inp) * (consts[1] * cos(theta * k_inp) + consts[2] * sin(theta * k_inp));
            solved = true;
        }
    }
    else {
        double r1 = roots.Nguyen[0];
        double r2 = roots.Nguyen[1];
        double r3 = roots.Nguyen[2];

        cout << "Nghiem PT dac trung (Thuc): " << r1 << ", " << r2 << ", " << r3 << endl;

        double M[3][3];
        double V[3] = {a0, a1, a2};
        vector<double> consts;

        bool distinct = (abs(r1 - r2) > EPSILON && abs(r1 - r3) > EPSILON && abs(r2 - r3) > EPSILON);
        bool triple = (abs(r1 - r2) < EPSILON && abs(r2 - r3) < EPSILON);

        if (distinct) {
            cout << "-> Dang: 3 nghiem thuc phan biet." << endl;
            for (int n = 0; n < 3; n++) {
                M[n][0] = pow(r1, n);
                M[n][1] = pow(r2, n);
                M[n][2] = pow(r3, n);
            }
            consts = giaihe(M, V);

            if (!consts.empty()) {
                cout << "\nCong thuc tong quat a[n]:" << endl;
                cout << "a[n] = " << consts[0] << "*(" << r1 << ")^n + "
                     << consts[1] << "*(" << r2 << ")^n + "
                     << consts[2] << "*(" << r3 << ")^n" << endl;

                cout << "\nNhap so hang thu k can tinh: ";
                cin >> k_inp;
                ak_result = consts[0] * pow(r1, k_inp) + consts[1] * pow(r2, k_inp) + consts[2] * pow(r3, k_inp);
                solved = true;
            }

        } else if (triple) {
            cout << "-> Dang: 1 nghiem thuc duy nhat (Boi 3)." << endl;
            for (int n = 0; n < 3; n++) {
                M[n][0] = pow(r1, n);
                M[n][1] = n * pow(r1, n);
                M[n][2] = n * n * pow(r1, n);
            }
            consts = giaihe(M, V);

            if (!consts.empty()) {
                cout << "\nCong thuc tong quat a[n]:" << endl;
                cout << "a[n] = (" << consts[0] << " + "
                     << consts[1] << "*n + "
                     << consts[2] << "*n^2) * (" << r1 << ")^n" << endl;

                cout << "\nNhap so hang thu k can tinh: ";
                cin >> k_inp;
                ak_result = (consts[0] + consts[1] * k_inp + consts[2] * k_inp * k_inp) * pow(r1, k_inp);
                solved = true;
            }

        } else {
            cout << "-> Dang: 1 nghiem don, 1 nghiem kep." << endl;
            double r_single, r_double;
            if (abs(r1 - r2) < EPSILON) {
                r_double = r1; r_single = r3;
            } else if (abs(r2 - r3) < EPSILON) {
                r_double = r2; r_single = r1;
            } else {
                r_double = r1; r_single = r2;
            }

            for (int n = 0; n < 3; n++) {
                M[n][0] = pow(r_single, n);
                M[n][1] = pow(r_double, n);
                M[n][2] = n * pow(r_double, n);
            }
            consts = giaihe(M, V);

            if (!consts.empty()) {
                cout << "\nCong thuc tong quat a[n]:" << endl;
                cout << "a[n] = " << consts[0] << " * (" << r_single << ")^n + "
                     << "(" << consts[1] << " + " << consts[2] << "*n) * (" << r_double << ")^n" << endl;

                cout << "\nNhap so hang thu k can tinh: ";
                cin >> k_inp;
                ak_result = consts[0] * pow(r_single, k_inp) + (consts[1] + consts[2] * k_inp) * pow(r_double, k_inp);
                solved = true;
            }
        }
    }

    if (solved) {
        cout << "Ket qua: a[" << k_inp << "] = " << ak_result << endl;
    }
}


int main() {
    while (true) {
        cout << "\n========================================\n";
        cout << "CHUONG TRINH GIAI PHUONG TRINH TRUY HOI\n";
        cout << "1. Giai phuong trinh truy hoi bac 1\n";
        cout << "2. Giai phuong trinh truy hoi bac 2\n";
        cout << "3. Giai phuong trinh truy hoi bac 3\n";
        cout << "0. Thoat\n";
        cout << "========================================\n";

        int choice;
        cout << "Nhap lua chon (0-3): ";
        cin >> choice;

        if (choice == 0) {
            cout << "Ket thuc chuong trinh.\n";
            break;
        } else if (choice == 1) {
            GiaiBac1();
        } else if (choice == 2) {
            GiaiBac2();
        } else if (choice == 3) {
            GiaiBac3();
        } else {
            cout << "Lua chon khong hop le! Vui long nhap lai.\n";
        }
    }
    return 0;
}
