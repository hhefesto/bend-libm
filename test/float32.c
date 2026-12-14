// The machine's IEEE-754 binary32 conversions and arithmetic, for the tests:
//   op 0..3: (double)((float)a +|-|*|/ (float)b) via SSE addss/subss/mulss/divss
//   op 4:    (double)(float)a via cvtsd2ss + cvtss2sd
//   op 5:    to_bits(a) returned in lo (hi = 0)
//   op 6:    of_bits(dl) returned as binary64

#include <string.h>

static double f32_d(u32 hi, u32 lo) {
  uint64_t b = ((uint64_t)hi << 32) | (uint64_t)lo;
  double d;
  memcpy(&d, &b, sizeof d);
  return d;
}

Term machine_f32_run(Env e, Term* f, IoWork* w) {
  u32 op = (u32)f[0];
  double da = f32_d((u32)f[1], (u32)f[2]);
  double db = f32_d((u32)f[3], (u32)f[4]);
  if (op == 5) {
    float fa = (float)da;
    u32 bits;
    memcpy(&bits, &fa, sizeof bits);
    return io_node(e, CID(Machine.W), (Term)(u32)0, (Term)bits);
  }
  double out;
  if (op == 6) {
    u32 bits = (u32)f[2];
    float fa;
    memcpy(&fa, &bits, sizeof fa);
    out = (double)fa;
  } else if (op == 4) {
    float fa = (float)da;
    out = (double)fa;
  } else {
    float fa = (float)da;
    float fb = (float)db;
    switch (op) {
      case 0: __asm__("addss %1, %0" : "+x"(fa) : "x"(fb)); break;
      case 1: __asm__("subss %1, %0" : "+x"(fa) : "x"(fb)); break;
      case 2: __asm__("mulss %1, %0" : "+x"(fa) : "x"(fb)); break;
      default: __asm__("divss %1, %0" : "+x"(fa) : "x"(fb)); break;
    }
    out = (double)fa;
  }
  uint64_t b;
  memcpy(&b, &out, sizeof b);
  return io_node(e, CID(Machine.W), (Term)(u32)(b >> 32), (Term)(u32)b);
}

static void __attribute__((constructor)) machine_f32_use(void) {
  io_eff(CID(Machine.f32), machine_f32_run);
}
