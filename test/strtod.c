// The machine's strtod, for the tests: Machine.strtod(s) answers the bits
// of the double glibc's strtod reads from s, or 0xffffffff_ffffffff (a NaN
// strtod never makes) when s is not all one number's text, so a Bend test
// compares Dec.bend with the C library in one process.

#include <stdlib.h>
#include <string.h>

Term machine_strtod_run(Env e, Term* f, IoWork* w) {
  u64 len;
  char* s = io_cstr(e, f[0], &len);
  char* end = s;
  double d = io_nul(s, len) ? 0.0 : strtod(s, &end);
  int whole = len > 0 && !io_nul(s, len) && end == s + len;
  free(s);
  uint64_t b;
  memcpy(&b, &d, sizeof b);
  if (!whole) {
    b = ~(uint64_t)0;
  }
  return io_node(e, CID(Machine.W), (Term)(u32)(b >> 32), (Term)(u32)b);
}

static void __attribute__((constructor)) machine_strtod_use(void) {
  io_eff(CID(Machine.strtod), machine_strtod_run);
}
