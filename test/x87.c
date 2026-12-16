// The machine's x87 division, for the tests: Machine.x87(xh, xl, yh, yl)
// answers the bits of (double)((long double)x / (long double)y), the
// division GCC emits for a long double quotient stored in a double
// (fdivp at the FPU's default 64-bit precision, then fstpl). The volatile
// keeps the quotient in memory as a long double, so the two roundings
// happen as in the compiled program.

#include <string.h>

static double x87_d(u32 hi, u32 lo) {
  uint64_t b = ((uint64_t)hi << 32) | (uint64_t)lo;
  double d;
  memcpy(&d, &b, sizeof d);
  return d;
}

Term machine_x87_run(Env e, Term* f, IoWork* w) {
  long double x = x87_d((u32)f[0], (u32)f[1]);
  long double y = x87_d((u32)f[2], (u32)f[3]);
  volatile long double q = x / y;
  double r = (double)q;
  uint64_t b;
  memcpy(&b, &r, sizeof b);
  return io_node(e, CID(Machine.W), (Term)(u32)(b >> 32), (Term)(u32)b);
}

static void __attribute__((constructor)) machine_x87_use(void) {
  io_eff(CID(Machine.x87), machine_x87_run);
}
