// The machine's SSE2 arithmetic, for the tests: Machine.sse(op, d, s)
// answers the bits of addsd/subsd/mulsd/divsd (op 0..3) with d the
// destination (the first source) and s the source, by inline assembly, so
// a Bend test compares Sse.bend with x86-64 itself, NaN payloads included.

#include <string.h>

static double sse_d(u32 hi, u32 lo) {
  uint64_t b = ((uint64_t)hi << 32) | (uint64_t)lo;
  double d;
  memcpy(&d, &b, sizeof d);
  return d;
}

Term machine_sse_run(Env e, Term* f, IoWork* w) {
  u32 op = (u32)f[0];
  double d = sse_d((u32)f[1], (u32)f[2]);
  double s = sse_d((u32)f[3], (u32)f[4]);
  switch (op) {
    case 0: __asm__("addsd %1, %0" : "+x"(d) : "x"(s)); break;
    case 1: __asm__("subsd %1, %0" : "+x"(d) : "x"(s)); break;
    case 2: __asm__("mulsd %1, %0" : "+x"(d) : "x"(s)); break;
    default: __asm__("divsd %1, %0" : "+x"(d) : "x"(s)); break;
  }
  uint64_t b;
  memcpy(&b, &d, sizeof b);
  return io_node(e, CID(Machine.W), (Term)(u32)(b >> 32), (Term)(u32)b);
}

static void __attribute__((constructor)) machine_sse_use(void) {
  io_eff(CID(Machine.sse), machine_sse_run);
}
