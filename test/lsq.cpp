// lsq <count> <seed>: LsqTest.bend's cases through Eigen, the same lines.
// Build without optimization tricks on the arithmetic:
//   g++ -std=c++17 -O0 -ffp-contract=off -march=x86-64 -I<eigen> lsq.cpp
// (x86-64 with SSE2 only: packets of two doubles, no FMA), and with
// -DEIGEN_DONT_VECTORIZE for the build without packets.
#include <Eigen/Dense>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <vector>

static uint32_t next(uint32_t s) {
  s ^= s << 13;
  s ^= s >> 17;
  s ^= s << 5;
  return s;
}
static double num(uint32_t r, double scale) { return (double(r) - 2147483648.0) * scale; }
static double pow2(uint32_t e) { return std::ldexp(1.0, -int(e)); }
static double step(uint32_t sel) { return sel == 0 ? 0.05 : sel == 1 ? 0.1 : sel == 2 ? 0.25 : 1.0; }
static void bits(double v) {
  uint64_t u;
  memcpy(&u, &v, 8);
  printf(" 0x%08x_%08x", unsigned(u >> 32), unsigned(u));
}

// polynomial_regression_2nd_degree's body (the fit of y = c0 + c1 x + c2 x^2)
static bool regression(const double x[], const double y[], int numP, double* c0Ptr, double* c1Ptr, double* c2Ptr,
                       double* stdDevPtr, double* averagePtr) {
  if (numP <= 3) return false;
  Eigen::Matrix<double, Eigen::Dynamic, 3> X(numP, 3);
  Eigen::VectorXd Y(numP);
  double average = 0;
  for (int i = 0; i < numP; ++i) {
    double xi = x[i];
    X(i, 0) = 1.0;
    X(i, 1) = xi;
    X(i, 2) = xi * xi;
    Y(i) = y[i];
    average += y[i];
  }
  *averagePtr = average / numP;
  Eigen::Vector3d C = X.colPivHouseholderQr().solve(Y);
  *c0Ptr = C(0);
  *c1Ptr = C(1);
  *c2Ptr = C(2);
  Eigen::VectorXd Y_pred = X * C;
  Eigen::VectorXd residuals = Y - Y_pred;
  double sse = residuals.squaredNorm();
  *stdDevPtr = std::sqrt(sse / (numP - 3));
  return true;
}

static void column(std::vector<double>& v, uint32_t t, double scale) {
  for (size_t i = 0; i < v.size(); i++) {
    t = next(t);
    v[i] = num(t, scale);
  }
}

// kinds 8 to 11: three drawn columns and solve(y)
static void general(long c, int n, uint32_t k, uint32_t s4, uint32_t sel) {
  std::vector<double> a(n), b(n), d(n), y(n);
  column(a, s4, pow2(20 + 4 * (sel & 3)));
  column(b, s4 ^ 2654435769u, pow2(20 + 4 * ((sel >> 2) & 3)));
  column(d, s4 ^ 1013904223u, pow2(20 + 4 * ((sel >> 4) & 3)));
  column(y, s4 ^ 123456789u, pow2(16));
  if (k == 11 && (sel & 64) == 64)
    for (int i = 0; i < n; i++) b[i] = a[i] * 2.0;
  for (int i = 0; i < n; i++) {
    volatile double p = b[i] * pow2(30);
    volatile double q = a[i] + p;
    if (k == 10) d[i] = q;
    if (k == 11) d[i] = a[i];
  }
  Eigen::Matrix<double, Eigen::Dynamic, 3> X(n, 3);
  Eigen::VectorXd Y(n);
  for (int i = 0; i < n; i++) {
    X(i, 0) = a[i];
    X(i, 1) = b[i];
    X(i, 2) = d[i];
    Y(i) = y[i];
  }
  Eigen::ColPivHouseholderQR<Eigen::Matrix<double, Eigen::Dynamic, 3>> qr(X);
  printf("%ld %d %u %d", c, n, k, int(qr.nonzeroPivots()));
  for (int j = 0; j < 3; j++) bits(qr.hCoeffs()(j));
  bits(qr.matrixQR()(0, 0));
  bits(qr.matrixQR()(0, 1));
  bits(qr.matrixQR()(0, 2));
  bits(qr.matrixQR()(1, 1));
  bits(qr.matrixQR()(1, 2));
  bits(qr.matrixQR()(2, 2));
  Eigen::Vector3d C = qr.solve(Y);
  for (int j = 0; j < 3; j++) bits(C(j));
  putchar('\n');
}

int main(int argc, char** argv) {
  const long count = argc > 1 ? atol(argv[1]) : 0;
  uint32_t s = argc > 2 ? uint32_t(strtoul(argv[2], nullptr, 10)) : 1;
  for (long c = 0; c < count; c++) {
    const uint32_t s1 = next(s), s2 = next(s1), s3 = next(s2), s4 = next(s3);
    const int n = 4 + int(s1 % 30);
    const uint32_t k = (s1 >> 8) % 12, flat = (s1 >> 16) % 8;
    const bool ties = k == 5 && (s3 & 4) == 4;
    const double a = ties ? 1.0 : num(s2, pow2(12)), b = ties ? -1.0 : num(s3, pow2(12));
    const uint32_t sel = s3;
    if (k >= 8) {
      general(c, n, k, s4, sel);
      s = next(next(next(next(next(s)))));
      continue;
    }
    std::vector<double> x(n), y(n);
    uint32_t t = s4;
    for (int i = 0; i < n; i++) {
      t = next(t);
      const uint32_t r = t;
      volatile double v;
      switch (k) {
        case 0: v = double(i) * step(sel & 3); break;
        case 1: v = double(i) * step(sel & 3); v = a + v; v = v - a; break;
        case 2: v = num(r, pow2(20)); break;
        case 3: v = num(r, pow2(31)); break;
        case 4: {
          const uint32_t w = (sel >> 3) & 3;
          v = w == 0 ? a : w == 1 ? 0.0 : w == 2 ? (i == 0 ? a : 0.0) : double(i) * pow2(520);
          break;
        }
        case 5: v = (r & 1) == 1 ? a : b; break;
        case 6: v = double(i) * step(sel & 3); break;
        default: v = double(i) * pow2(20 + 10 * ((sel >> 2) % 5)); break;
      }
      x[i] = v;
    }
    t = s4 ^ 2654435769u;
    for (int i = 0; i < n; i++) {
      t = next(t);
      const uint32_t r = t;
      volatile double q0 = double(sel & 255), q1 = double((sel >> 8) & 255) * x[i], xx = x[i] * x[i];
      volatile double q2 = double((sel >> 16) & 255) * xx;
      volatile double quad = q0 + q1;
      quad = quad + q2;
      y[i] = flat == 0 ? 0.0 : flat == 1 ? b : k == 6 ? double(quad) : num(r, pow2(16));
    }
    Eigen::Matrix<double, Eigen::Dynamic, 3> X(n, 3);
    for (int i = 0; i < n; i++) {
      X(i, 0) = 1.0;
      X(i, 1) = x[i];
      X(i, 2) = x[i] * x[i];
    }
    Eigen::ColPivHouseholderQR<Eigen::Matrix<double, Eigen::Dynamic, 3>> qr(X);
    printf("%ld %d %u %d", c, n, k, int(qr.nonzeroPivots()));
    for (int j = 0; j < 3; j++) bits(qr.hCoeffs()(j));
    bits(qr.matrixQR()(0, 0));
    bits(qr.matrixQR()(0, 1));
    bits(qr.matrixQR()(0, 2));
    bits(qr.matrixQR()(1, 1));
    bits(qr.matrixQR()(1, 2));
    bits(qr.matrixQR()(2, 2));
    double c0, c1, c2, sd, mean;
    if (regression(x.data(), y.data(), n, &c0, &c1, &c2, &sd, &mean)) {
      bits(c0);
      bits(c1);
      bits(c2);
      bits(sd);
      bits(mean);
    } else
      printf(" none");
    putchar('\n');
    s = next(next(next(next(next(s)))));
  }
  return 0;
}
