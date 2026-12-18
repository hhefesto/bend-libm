// eigen3 <count> <seed>: Eigen3Test.bend's cases through Eigen, the same lines.
// Build without optimization tricks on the arithmetic:
//   g++ -std=c++17 -O0 -ffp-contract=off -march=x86-64 -I<eigen> eigen3.cpp
// (x86-64 with SSE2 only, no FMA), and with -DEIGEN_DONT_VECTORIZE for the
// build without packets.
#include <Eigen/Core>
#include <Eigen/Eigenvalues>
#include <Eigen/QR>
#include <cmath>
#include <complex>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>

typedef std::complex<double> Z;

static uint32_t next(uint32_t s) {
  s ^= s << 13;
  s ^= s >> 17;
  s ^= s << 5;
  return s;
}
static double num(uint32_t r, double scale) { return (double(r) - 2147483648.0) * scale; }
static double pow2(uint32_t e) { return std::ldexp(1.0, -int(e)); }
static void bits(double v) {
  uint64_t u;
  memcpy(&u, &v, 8);
  printf(" 0x%08x_%08x", unsigned(u >> 32), unsigned(u));
}
static void zbits(Z z) { bits(z.real()); bits(z.imag()); }
static bool fin(Z z) { return std::isfinite(z.real()) && std::isfinite(z.imag()); }

int main(int argc, char** argv) {
  const long count = argc > 1 ? atol(argv[1]) : 0;
  uint32_t s = argc > 2 ? uint32_t(strtoul(argv[2], nullptr, 10)) : 1;
  for (long i = 0; i < count; i++) {
    const uint32_t s1 = next(s), sel = next(s1);
    const uint32_t kind = (s1 >> 8) % 8;
    uint32_t t = sel;
    double a[24];
    for (int k = 0; k < 18; k++) {
      t = next(t);
      a[k] = num(t, pow2(28 + 3 * ((sel >> (2 * (k / 2))) & 3)));
    }
    for (int k = 18; k < 24; k++) {
      t = next(t);
      a[k] = num(t, pow2(31));
    }
    Z m[3][3];
    for (int r = 0; r < 3; r++)
      for (int c = 0; c < 3; c++) m[r][c] = Z(a[2 * (3 * r + c)], a[2 * (3 * r + c) + 1]);
    if (kind == 4)
      for (auto& row : m)
        for (Z& z : row) z = Z(z.real(), 0.0);
    if (kind == 5) m[1][0] = m[2][0] = m[2][1] = Z(0.0, 0.0);
    if (kind == 6) {
      m[0][1] = m[1][0] = Z(m[0][1].real(), 0.0);
      m[0][2] = m[2][0] = Z(m[0][2].real(), 0.0);
      m[1][2] = m[2][1] = Z(m[1][2].real(), 0.0);
    }
    if (kind == 7)
      for (int c = 0; c < 3; c++) m[2][c] = m[0][c];
    Eigen::Matrix3cd A;
    for (int r = 0; r < 3; r++)
      for (int c = 0; c < 3; c++) A(r, c) = m[r][c];
    printf("%ld %u", i, kind);
    Eigen::ComplexEigenSolver<Eigen::Matrix3cd> ces;
    ces.compute(A);
    Eigen::VectorXcd values = ces.eigenvalues();
    Eigen::MatrixXcd vectors = ces.eigenvectors();
    bool ok = ces.info() == Eigen::Success;
    for (int r = 0; r < 3 && ok; r++) {
      ok = ok && fin(values(r));
      for (int c = 0; c < 3; c++) ok = ok && fin(vectors(r, c));
    }
    if (!ok) printf(" none");
    else {
      for (int r = 0; r < 3; r++) zbits(values(r));
      for (int r = 0; r < 3; r++)
        for (int c = 0; c < 3; c++) zbits(vectors(r, c));
    }
    Eigen::Vector3cd rhs(Z(1.0, 0.0), Z(0.0, 0.0), Z(0.0, 0.0));
    if (kind % 2 == 1) rhs = Eigen::Vector3cd(Z(a[18], a[19]), Z(a[20], a[21]), Z(a[22], a[23]));
    auto solver = A.colPivHouseholderQr();
    Eigen::Vector3cd x = solver.solve(rhs);
    if (!(fin(x(0)) && fin(x(1)) && fin(x(2)))) printf(" none");
    else
      for (int r = 0; r < 3; r++) zbits(x(r));
    putchar('\n');
    s = next(next(next(s)));
  }
  return ferror(stdout) ? 1 : 0;
}
