// The machine's libm, for the tests: Machine.libm(fn, x, y) answers the
// bits of glibc's function fn at x (and y), so a Bend test compares
// bend-libm with the C library in one process. Run the test with
// GLIBC_TUNABLES=glibc.cpu.hwcaps=-AVX2,-FMA so glibc picks its generic
// routines, the ones bend-libm ports.

#include <math.h>
#include <string.h>

static double machine_d(u32 hi, u32 lo) {
  uint64_t b = ((uint64_t)hi << 32) | (uint64_t)lo;
  double d;
  memcpy(&d, &b, sizeof d);
  return d;
}

Term machine_libm_run(Env e, Term* f, IoWork* w) {
  u32 fn = (u32)f[0];
  volatile double x = machine_d((u32)f[1], (u32)f[2]);
  volatile double y = machine_d((u32)f[3], (u32)f[4]);
  volatile double r;
  switch (fn) {
    case 0: r = exp(x); break;
    case 1: r = log(x); break;
    case 2: r = pow(x, y); break;
    case 3: r = sin(x); break;
    case 4: r = cos(x); break;
    case 5: r = atan(x); break;
    case 6: r = log10(x); break;
    case 7: r = erf(x); break;
    case 8: r = hypot(x, y); break;
    case 9: r = atan2(x, y); break;
    case 10: r = erfc(x); break;
    case 11: r = floor(x); break;
    case 12: r = ceil(x); break;
    case 13: r = trunc(x); break;
    case 14: r = fmod(x, y); break;
    case 15: r = sqrt(x); break;
    default: r = NAN; break;
  }
  double rr = r;
  uint64_t b;
  memcpy(&b, &rr, sizeof b);
  return io_node(e, CID(Machine.W), (Term)(u32)(b >> 32), (Term)(u32)b);
}

static void __attribute__((constructor)) machine_libm_use(void) {
  io_eff(CID(Machine.libm), machine_libm_run);
}
